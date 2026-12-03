"""Native scheduler regression for pre-existing validation and failed FastQC outputs."""
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
import sys

from mock_tools import fastq_text
from test_workflow import MOCK_TOOLS, REPO, Workflow


def create_local(workspace, size, projects=5):
    fixture = Workflow(workspace)
    raw = workspace / "raw"
    raw.mkdir()
    runs = [f"SRR{1_000_000 + number}" for number in range(size)]
    for run in runs:
        for mate in (1, 2):
            (raw / f"{run}_{mate}.fastq.gz").write_bytes(
                gzip.compress(fastq_text(run, f"_{mate}", 2).encode(), mtime=0))
    fixture.rows([(run, f"PRJNA{10_000 + number % projects}", "PAIRED")
                  for number, run in enumerate(runs)])
    fixture.config["input"].update(mode="fastq", fastq_dir=str(raw))
    fixture.save_config()
    return fixture, runs, raw


def install_removed_option_failure(fixture):
    executable = fixture.workspace / "bin/fastqc"
    executable.unlink()
    executable.write_text(
        "#!/usr/bin/env python3\n"
        "import os, re, sys\n"
        "from pathlib import Path\n"
        "if '--version' not in sys.argv and os.environ.get('TEST_OLD_FASTQC'):\n"
        "    print('Unknown option: noextract', file=sys.stderr)\n"
        "    raise SystemExit(2)\n"
        f"exec(compile(Path({str(MOCK_TOOLS)!r}).read_text(), {str(MOCK_TOOLS)!r}, 'exec'), "
        f"{{'__name__': '__main__', '__file__': {str(MOCK_TOOLS)!r}}})\n"
    )
    executable.chmod(0o755)


def snapshot(paths):
    return {str(path): (hashlib.sha256(path.read_bytes()).hexdigest(), path.stat().st_mtime_ns)
            for path in paths}


def test_resume_prevalidated_runs_without_repeated_jobs_or_unresolved_inputs(tmp_path):
    fixture, runs, raw = create_local(tmp_path, 30)
    fixture.prepare_metadata()
    validations = [fixture.results / f"work/validate/{run}.json" for run in runs[:22]]
    assets = fixture.results / "work/samba-assets.json"
    fixture.invoke("--cores", "100", "--", *map(str, validations), str(assets))
    assert all(json.loads(path.read_text())["status"] == "PASS" for path in validations)
    preserved = snapshot([fixture.results / "work/metadata/status.json", assets, *validations])
    originals = snapshot(raw.iterdir())

    install_removed_option_failure(fixture)
    fixture.env["TEST_OLD_FASTQC"] = "1"
    failed = [fixture.results / f"work/fastqc/{run}/R{mate}.json"
              for run in runs[:8] for mate in (1, 2)]
    fixture.invoke("--cores", "100", "--", *map(str, failed))
    assert all(json.loads(path.read_text())["status"] == "ERROR" for path in failed)
    del fixture.env["TEST_OLD_FASTQC"]

    metrics = tmp_path / "scheduler-metrics.json"
    fixture.env["TEST_DAG_METRICS"] = str(metrics)
    command = fixture.command("--cores", "100", "--resources", "samba_slots=8",
                              "--set-threads", "samba_analysis=8", "--keep-going",
                              "--forcerun", *map(str, failed), "--", "all", *map(str, failed))
    result = subprocess.run([sys.executable, str(Path(__file__).with_name("scheduler_probe.py")),
                             *command[1:]], cwd=REPO, env=fixture.env, capture_output=True,
                            text=True, timeout=240)
    log = result.stdout + result.stderr
    (tmp_path / "scheduler.log").write_text(log)
    assert result.returncode == 0, log
    assert "<TBD>" not in log and "IsADirectoryError" not in log
    assert snapshot([Path(name) for name in preserved]) == preserved
    assert snapshot(raw.iterdir()) == originals
    assert all(fixture.status(f"work/run-qc/{run}.json")["status"] == "PASS" for run in runs)
    assert not fixture.get_events("prefetch") and not fixture.get_events("fasterq-dump")

    evidence = json.loads(metrics.read_text())
    attempts = Counter(entry["wildcards"].get("run") for entry in evidence["ready"]
                       if entry["rule"] == "decide_run")
    assert attempts == Counter({run: 1 for run in runs})
    assert not any(entry["incomplete_input_expand"] for entry in evidence["ready"])
    assert evidence["dags"][-1]["checkpoints"] == 5
    # Replacements are limited to the five group plans, not every Run/file.
    assert evidence["dags"][-1]["inactive_job_ids"] < 4 * (5 + 1) ** 2
    assert evidence["replacements"] < 4 * (5 + 1) ** 2
    completed_events = fixture.get_events()
    fixture.run()
    assert fixture.get_events() == completed_events
