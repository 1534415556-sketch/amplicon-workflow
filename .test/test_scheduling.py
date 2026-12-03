"""Native Snakemake scheduler simulations, not DADA2 performance benchmarks.

The jobs sleep and log their declared resource allocations; no FASTQ or
biological analysis is run. Actual CPU use and memory require host monitoring.
"""

import json
import os
from pathlib import Path
import subprocess
import sys


SNAKEMAKE = os.environ.get("SNAKEMAKE", "snakemake")
JOB_SCRIPT = r'''
import fcntl
import json
from pathlib import Path
import sys
import time

events, output, phase, job, threads, pre_cpu, barrier = sys.argv[1:]
threads, pre_cpu, barrier = map(int, (threads, pre_cpu, barrier))

def event(kind):
    with open(events, "a+") as stream:
        fcntl.flock(stream, fcntl.LOCK_EX)
        stream.seek(0)
        previous = [json.loads(line) for line in stream]
        ordinal = 1 + sum(item["phase"] == phase and item["kind"] == "start" for item in previous)
        stream.seek(0, 2)
        stream.write(json.dumps(dict(kind=kind, phase=phase, job=job, threads=threads,
                                    pre_cpu=pre_cpu, time=time.monotonic_ns())) + "\n")
        stream.flush()
        return ordinal

ordinal = event("start")
deadline = time.monotonic() + 20
while barrier:
    with open(events) as stream:
        fcntl.flock(stream, fcntl.LOCK_SH)
        started = sum(item["phase"] == phase and item["kind"] == "start"
                      for item in map(json.loads, stream))
    if started >= barrier:
        break
    if time.monotonic() > deadline:
        raise RuntimeError("The scheduler did not fill the expected initial resource slots")
    time.sleep(0.02)
# Hold one initial analysis longer to check continuous refill, rather than rounds.
time.sleep(1.5 if barrier and phase == "samba" and ordinal == 1 else 0.35)
Path(output).parent.mkdir(parents=True, exist_ok=True)
Path(output).touch()
event("end")
'''


def run_scheduler(workspace, rules, *, cores, extra=()):
    script = workspace / "record_job.py"
    script.write_text(JOB_SCRIPT)
    snakefile = workspace / "Snakefile"
    snakefile.write_text(
        f"PYTHON = {sys.executable!r}\nJOB = {str(script)!r}\n"
        f"EVENTS = {str(workspace / 'events.jsonl')!r}\n" + rules
    )
    result = subprocess.run(
        [SNAKEMAKE, "--snakefile", str(snakefile), "--directory", str(workspace),
         "--runtime-source-cache-path", str(workspace / "source-cache"),
         "--cores", str(cores), "--scheduler", "greedy", "--resources",
         "pre_cpu=40", "samba_slots=8", "mem_mb=400000", *extra],
        capture_output=True, text=True, timeout=90,
    )
    (workspace / "scheduler.log").write_text(result.stdout + result.stderr)
    assert result.returncode == 0, result.stdout + result.stderr
    return [json.loads(line) for line in (workspace / "events.jsonl").read_text().splitlines()]


def test_eight_analysis_groups_and_shared_preprocessing_budget(tmp_path):
    events = run_scheduler(tmp_path, r'''
rule all:
    input:
        expand("analysis/{group}.done", group=range(12)),
        expand("pre/{run}.done", run=range(15))

rule samba_analysis:
    output: "analysis/{group}.done"
    threads: 8
    priority: 100
    resources:
        samba_slots=1,
        mem_mb=1000,
        pre_cpu=0
    shell:
        "{PYTHON:q} {JOB:q} {EVENTS:q} {output:q} samba {wildcards.group} {threads} {resources.pre_cpu} 8"

rule preprocess:
    output: "pre/{run}.done"
    threads: 4
    priority: 20
    resources:
        pre_cpu=lambda wildcards, threads: threads,
        mem_mb=1000
    shell:
        "{PYTHON:q} {JOB:q} {EVENTS:q} {output:q} pre {wildcards.run} {threads} {resources.pre_cpu} 10"
''', cores=112)
    active = {}
    maximum_groups = maximum_analysis_threads = maximum_pre_cpu = maximum_total = 0
    for event in sorted(events, key=lambda item: item["time"]):
        key = event["phase"], event["job"]
        if event["kind"] == "start":
            assert key not in active
            active[key] = event
            if event["phase"] == "samba":
                assert event["threads"] == 8 and event["pre_cpu"] == 0
            else:
                assert event["pre_cpu"] == event["threads"] == 4
        else:
            assert key in active
            del active[key]
        analysis = [item for item in active.values() if item["phase"] == "samba"]
        analysis_threads = sum(item["threads"] for item in analysis)
        pre_cpu = sum(item["pre_cpu"] for item in active.values())
        total = sum(item["threads"] for item in active.values())
        assert len(analysis) <= 8 and analysis_threads <= 64
        assert pre_cpu <= 40 and total <= 112
        maximum_groups = max(maximum_groups, len(analysis))
        maximum_analysis_threads = max(maximum_analysis_threads, analysis_threads)
        maximum_pre_cpu = max(maximum_pre_cpu, pre_cpu)
        maximum_total = max(maximum_total, total)
    assert not active
    assert maximum_groups == 8 and maximum_analysis_threads == 64
    assert maximum_pre_cpu == 40
    starts = [item for item in events if item["phase"] == "samba" and item["kind"] == "start"]
    assert len(starts) == 12
    slow_end = next(item["time"] for item in events
                    if item["phase"] == "samba" and item["kind"] == "end" and item["job"] == starts[0]["job"])
    assert starts[8]["time"] < slow_end, "A ready group should refill a free slot while another group is still running"
    (tmp_path / "observed_limits.json").write_text(json.dumps({
        "maximum_samba_groups": maximum_groups, "maximum_samba_declared_threads": maximum_analysis_threads,
        "maximum_pre_cpu": maximum_pre_cpu, "maximum_total_declared_threads": maximum_total,
        "scope": "native scheduler simulation; not measured DADA2 CPU or memory",
    }, indent=2))


def test_checkpoint_expansion_prioritizes_newly_ready_analysis(tmp_path):
    events = run_scheduler(tmp_path, r'''
def ready_analyses(wildcards):
    plan = checkpoints.plan_project.get().output[0]
    with open(plan) as stream:
        return expand("analysis/{group}.done", group=stream.read().split())

rule all:
    input:
        "pre/unrelated.done",
        ready_analyses

checkpoint plan_project:
    output: "plan.txt"
    threads: 8
    priority: 90
    shell: "printf 'one two\n' > {output:q}"

rule samba_analysis:
    input: "plan.txt"
    output: "analysis/{group}.done"
    threads: 8
    priority: 100
    resources:
        samba_slots=1,
        pre_cpu=0
    shell:
        "{PYTHON:q} {JOB:q} {EVENTS:q} {output:q} samba {wildcards.group} {threads} {resources.pre_cpu} 0"

rule preprocess:
    output: "pre/unrelated.done"
    threads: 8
    priority: 20
    resources:
        pre_cpu=lambda wildcards, threads: threads
    shell:
        "{PYTHON:q} {JOB:q} {EVENTS:q} {output:q} pre unrelated {threads} {resources.pre_cpu} 0"
''', cores=8)
    assert [item["phase"] for item in events if item["kind"] == "start"] == ["samba", "samba", "pre"]


def test_callable_priority_keeps_project_preprocessing_together(tmp_path):
    events = run_scheduler(tmp_path, r'''
def project_priority(wildcards):
    return {"A": 20, "B": 70}[wildcards.project]

rule all:
    input: expand("screen/{project}.done", project=["A", "B"])

rule retrieve:
    output: "retrieve/{project}.done"
    threads: 1
    priority: project_priority
    resources:
        pre_cpu=lambda wildcards, threads: threads
    shell:
        "{PYTHON:q} {JOB:q} {EVENTS:q} {output:q} pre {wildcards.project}.retrieve {threads} {resources.pre_cpu} 0"

rule screen:
    input: "retrieve/{project}.done"
    output: "screen/{project}.done"
    threads: 1
    priority: project_priority
    resources:
        pre_cpu=lambda wildcards, threads: threads
    shell:
        "{PYTHON:q} {JOB:q} {EVENTS:q} {output:q} pre {wildcards.project}.screen {threads} {resources.pre_cpu} 0"
''', cores=1)
    assert [item["job"] for item in events if item["kind"] == "start"] == [
        "B.retrieve", "B.screen", "A.retrieve", "A.screen",
    ]
