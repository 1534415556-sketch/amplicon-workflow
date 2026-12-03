"""End-to-end fixtures for the real Snakemake graph with command doubles."""

import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import signal
import subprocess
import time

import pytest

from mock_tools import fastq_text


REPO = Path(__file__).resolve().parents[1]
SNAKEMAKE = os.environ.get("SNAKEMAKE", "snakemake")
MOCK_TOOLS = Path(__file__).with_name("mock_tools.py")
TOOLS = ("prefetch", "vdb-validate", "fasterq-dump", "gzip", "fastqc", "pimento", "seqkit", "multiqc", "Rscript")


def git(directory, *args):
    return subprocess.check_output(["git", "-C", directory, *args], text=True).strip()


def write_tsv(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["run_accession", "bioproject", "library_layout"])
        writer.writerows(rows)


def tsv(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


class Workflow:
    def __init__(self, workspace):
        self.workspace = workspace
        self.results = workspace / "results"
        self.samples = workspace / "samples.tsv"
        self.configfile = workspace / "test-config.json"
        self.events = workspace / "events.jsonl"
        tools = workspace / "bin"
        tools.mkdir()
        for tool in TOOLS:
            (tools / tool).symlink_to(MOCK_TOOLS)

        self.env = os.environ.copy()
        self.env["PATH"] = f"{tools}{os.pathsep}{self.env['PATH']}"
        self.env["TEST_EVENTS"] = str(self.events)
        self.config = {
            "input": {"mode": "sra", "accessions": str(workspace / "accessions.txt"),
                      "fastq_dir": "", "fastq_map": "", "pair_policy": "review"},
            "metadata": {"cache": str(self.samples), "timeout": 1, "retries": 1},
            "output_dir": str(self.results),
            "download": {
                "min_free_gib": 0, "max_size": "u",
            },
            "samba": self.samba_assets(),
            "environments": {},
        }
        self.save_config()

    def samba_assets(self):
        source = self.workspace / "samba"
        source.mkdir()
        launcher = source / "bin" / "samba.sh"
        launcher.parent.mkdir()
        launcher.write_text('exec "$TEST_MOCKS" samba "$@"\n')
        self.env["TEST_MOCKS"] = str(MOCK_TOOLS)
        for script in (
            "scripts/analyse_project.sh", "scripts/analysis/library_layout.sh",
            "scripts/analysis/project_quality_check_dada2.R", "scripts/analysis/collapse_asv_to_genus.R",
            "license.md",
        ):
            path = source / script
            path.parent.mkdir(exist_ok=True, parents=True)
            path.write_text("# Minimal test checkout\n")
        for layout in ("SE", "PE"):
            (source / "scripts" / "analysis" / f"{layout}_dada2.R").write_text(
                'filtpathFq <- file.path(pathFq, "filtered")\n'
                'out <- out[out[, "reads.out"] > 0, ]\n'
                'test_call(multithread=TRUE)\n'
            )
        (source / "scripts" / "analyse_project.sh").write_text(
            'echo "PROGRESS -- Re-analysing project as : ${library_layout}"\n'
            '    Rscript ${ANALYSIS_SCRIPTS}/SE_dada2.R ${study_folder} ${refdb} '
            '> ${study_folder}/logs/dada2.log 2>&1\n'
        )
        git(source, "init", "--quiet")
        git(source, "add", ".")
        git(source, "-c", "user.name=Workflow Test", "-c", "user.email=workflow@example.invalid",
            "commit", "--quiet", "-m", "Create synthetic saMBA fixture")
        reference = self.workspace / "reference.fa.gz"
        reference.write_bytes(gzip.compress(b">Bacteria;Test;\nACGTACGT\n", mtime=0))
        return {
            "source": str(source),
            "commit": git(source, "rev-parse", "HEAD"),
            "reference": str(reference),
            "reference_md5": hashlib.md5(reference.read_bytes()).hexdigest(),
            "reference_sha256": hashlib.sha256(reference.read_bytes()).hexdigest(),
        }

    def save_config(self):
        self.configfile.write_text(json.dumps(self.config))

    def rows(self, rows):
        write_tsv(self.samples, [(run, project, layout or "SINGLE") for run, project, layout in rows])
        Path(self.config["input"]["accessions"]).write_text("".join(f"{row[0]}\n" for row in rows))

    def command(self, *args):
        return [
            SNAKEMAKE, "--snakefile", str(REPO / "workflow" / "Snakefile"),
            "--directory", str(self.workspace), "--configfile", str(self.configfile),
            "--runtime-source-cache-path", str(self.workspace / "source-cache"),
            "--cores", "8", "--resources", "download_slots=4", "conversion_slots=2",
            "fastqc_slots=4", "pimento_slots=2", "samba_slots=2", "--retries", "0",
            *args,
        ]

    def invoke(self, *args, expected=0, timeout=160):
        result = subprocess.run(self.command(*args), cwd=REPO, env=self.env,
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                text=True, timeout=timeout)
        if expected == 0:
            assert result.returncode == 0, result.stdout
        else:
            assert result.returncode != 0, result.stdout
        return result.stdout

    def prepare_metadata(self, *, dry_run=False, expected=0):
        args = ("--dry-run", "prepare_metadata") if dry_run else ("prepare_metadata",)
        return self.invoke(*args, expected=expected)

    def run(self, *args, expected=0):
        # Metadata is an explicit native initialization target, not a checkpoint
        # that discovers all other checkpoints during DAG construction.
        dry_run = "--dry-run" in args or "-n" in args
        metadata = self.prepare_metadata(dry_run=dry_run, expected=expected)
        if expected or dry_run and not (self.results / "work/metadata/status.json").exists():
            return metadata
        return metadata + self.invoke(*args, expected=expected)

    def status(self, relative):
        return json.loads((self.results / relative).read_text())

    def get_events(self, tool=None, run=None):
        if not self.events.exists():
            return []
        return [
            entry for entry in map(json.loads, self.events.read_text().splitlines())
            if (tool is None or tool == entry["tool"]) and (run is None or run == entry["run"])
        ]

    def group_status(self, group):
        return [
            json.loads(path.read_text())
            for path in (self.results / "analysis" / group).glob("*/status.json")
        ]


@pytest.fixture
def workflow(tmp_path):
    return Workflow(tmp_path)


def test_qc_and_analysis_branching(workflow):
    workflow.rows([
        ("SRR101", "PRJNA100", "SINGLE"), ("SRR102", "PRJNA100", "PAIRED"),
        ("SRR103", "PRJNA100", "PAIRED"),
        *[(f"SRR{number}", "PRJNA200", "") for number in range(104, 117)],
        ("SRR130", "PRJNA300", "SINGLE"), ("SRR131", "PRJNA310", "PAIRED"),
        ("SRR140", "PRJNA400", "SINGLE"), ("SRR141", "PRJNA400", "SINGLE"),
        ("SRR145", "PRJNA450", "SINGLE"),
    ])
    workflow.run("--keep-going")
    results = workflow.results
    for run, status, layout in [
        ("SRR101", "PASS", "SE"), ("SRR102", "PASS", "PE"),
        ("SRR103", "PASS", "PE_WITH_ORPHAN"), ("SRR104", "REVIEW", "R1_ONLY"),
        ("SRR105", "REVIEW", "R2_ONLY"), ("SRR106", "REVIEW", "PAIR_MISMATCH"),
        ("SRR107", "ERROR", "INCOMPLETE"), ("SRR108", "ERROR", "INCOMPLETE"),
        ("SRR109", "ERROR", ""),
    ]:
        record = workflow.status(f"work/validate/{run}.json")
        assert record["status"] == status, record
        assert record["actual_layout"] == layout, record

    orphan = workflow.status("work/validate/SRR103.json")
    assert orphan["selected_roles"] == ["R1", "R2"]
    assert orphan["ignored_roles"] == ["ORPHAN"]
    assert orphan["reported_layout"] == "PAIRED"
    assert {row["run_accession"] for row in tsv(results / "reports" / "fastq_ready_auto.tsv")} == {
        "SRR101", "SRR102", "SRR103", "SRR130", "SRR131", "SRR140", "SRR141", "SRR145",
    }
    assert not (results / "download" / "sra" / "SRR101").exists()
    assert (results / "download" / "sra" / "SRR106" / "SRR106.sra").is_file()
    assert (results / "download" / "sra" / "SRR109" / "SRR109.sra.tmp").is_file()
    for run, status in (("SRR110", "REVIEW"), ("SRR111", "REVIEW"), ("SRR115", "ERROR")):
        assert workflow.status(f"work/fastqc/{run}/SE.json")["status"] == status
        assert not workflow.get_events("pimento_std", run)
        assert not workflow.get_events("pimento_atp", run)
    assert all(event["merged"] for event in workflow.get_events("pimento_std", "SRR101"))
    assert len(workflow.get_events("pimento_std", "SRR101")) == 2
    assert not any(event["merged"] for event in workflow.get_events("pimento_std", "SRR102"))
    assert len(workflow.get_events("pimento_atp", "SRR102")) == 2
    assert workflow.status("work/pimento/SRR112/SE/merged.json")["std_positive"]
    assert workflow.status("work/pimento/SRR113/SE/atp.json")["atp_5p"]
    assert workflow.status("work/pimento/SRR114/SE/merged.json")["status"] == "ERROR"
    assert workflow.status("work/pimento/SRR116/R1/unmerged.json")["std_positive"]
    assert not workflow.status("work/pimento/SRR116/R2/unmerged.json")["std_positive"]
    candidates = {row["run_accession"] for row in tsv(results / "reports" / "pimento_auto_candidates.tsv")}
    assert "SRR113" in candidates and "SRR112" not in candidates
    assert workflow.group_status("PRJNA100__SE")[0]["status"] == "PASS"
    assert workflow.group_status("PRJNA100__PE")[0]["status"] == "PASS"
    assert not workflow.group_status("PRJNA200__SE")
    assert workflow.group_status("PRJNA300__SE")[0]["status"] == "REVIEW"
    fallback = workflow.group_status("PRJNA310__PE")[0]
    assert fallback["status"] == "PASS"
    assert fallback["effective_analysis_layout"] == "SE"
    sample_losses = tsv(results / "reports" / "samba_sample_losses.tsv")
    assert {row["run_accession"] for row in sample_losses} == {"SRR141"}
    assert workflow.group_status("PRJNA450__SE")[0]["status"] == "ERROR"
    for report in ("run_status", "download_failures", "fastqc_failures", "pimento_failures",
                   "samba_failures", "failures", "manual_review_runs", "samba_projects"):
        assert tsv(results / "reports" / f"{report}.tsv"), report
    assert workflow.status("reports/multiqc/status.json")["status"] == "PASS"


def test_project_progress_and_group_input_version(workflow):
    workflow.env["TEST_WAIT_FOR_RUN"] = "SRR150"
    workflow.rows([("SRR190", "PRJNA900", "SINGLE"), ("SRR150", "PRJNA500", "SINGLE")])
    workflow.run("--keep-going")
    first = workflow.group_status("PRJNA500__SE")
    assert len(first) == 1 and first[0]["status"] == "PASS"
    assert workflow.group_status("PRJNA900__SE")[0]["status"] == "PASS"
    first_calls = workflow.get_events("samba", "SRR150")
    assert first_calls[0]["members"] == ["SRR150"]

    workflow.rows([
        ("SRR190", "PRJNA900", "SINGLE"), ("SRR150", "PRJNA500", "SINGLE"),
        ("SRR151", "PRJNA500", "SINGLE"),
    ])
    workflow.run("--keep-going")
    versions = workflow.group_status("PRJNA500__SE")
    assert len(versions) == 2
    assert len({entry["signature"] for entry in versions}) == 2
    assert workflow.get_events("samba", "SRR150")[-1]["members"] == ["SRR150", "SRR151"]
    assert len(workflow.get_events("samba", "SRR190")) == 1
    assert len(workflow.get_events("prefetch", "SRR150")) == 1


def legacy_marker(legacy, run, project, *, damage=False):
    destination = legacy / "fastq_raw" / run
    destination.mkdir(parents=True)
    fastq = destination / f"{run}.fastq.gz"
    fastq.write_bytes(gzip.compress(fastq_text(run, "", 2).encode(), mtime=0))
    files = [{
        "role": "SE", "name": fastq.name, "reads": 2, "bytes": fastq.stat().st_size,
        "mtime_ns": fastq.stat().st_mtime_ns,
    }]
    marker = {"run": run, "project": project, "layout": "SE", "status": "PASS", "files": files}
    (destination / "validated.json").write_text(json.dumps(marker))
    state = legacy / "status" / "download"
    state.mkdir(parents=True, exist_ok=True)
    (state / f"{run}.json").write_text(json.dumps({**marker, "sra_retained": 0}))
    if damage:
        fastq.write_bytes(fastq.read_bytes()[:-6])
    return fastq


def test_local_input_without_markers_and_external_files_unchanged(workflow):
    legacy = workflow.workspace / "legacy"
    adopted = legacy_marker(legacy, "SRR160", "PRJNA600")
    invalid = legacy_marker(legacy, "SRR161", "PRJNA600", damage=True)
    (legacy / ".download.lock").touch()
    original = adopted.read_bytes()
    bad_bytes = invalid.read_bytes()
    workflow.config["input"].update(mode="fastq", fastq_dir=str(legacy / "fastq_raw"))
    for marker in legacy.rglob("validated.json"):
        marker.unlink()
    workflow.save_config()
    workflow.rows([(f"SRR{run}", "PRJNA600", "SINGLE") for run in range(160, 163)])
    workflow.run("--keep-going")
    assert not workflow.get_events("prefetch")
    valid = workflow.status("work/validate/SRR160.json")
    assert valid["status"] == "PASS" and valid["source"] == "local"
    assert valid["files"][0]["sha256"] == hashlib.sha256(original).hexdigest()
    assert workflow.status("work/validate/SRR161.json")["status"] == "ERROR"
    assert workflow.status("work/validate/SRR162.json")["status"] == "ERROR"
    assert adopted.read_bytes() == original and invalid.read_bytes() == bad_bytes
    assert (legacy / ".download.lock").is_file()


def test_disk_guard_and_schema(workflow):
    workflow.rows([("SRR170", "PRJNA700", "SINGLE")])
    workflow.config["download"]["min_free_gib"] = 1_000_000
    workflow.save_config()
    workflow.run()
    validation = workflow.status("work/validate/SRR170.json")
    assert validation["status"] == "PENDING"
    assert validation["reason"] == "insufficient_disk_space"
    assert not workflow.get_events("prefetch")

    workflow.config["download"]["min_free_gib"] = -1
    workflow.save_config()
    assert "min_free_gib" in workflow.run("--dry-run", expected=1)


def test_interruption_and_safe_resume(workflow):
    workflow.rows([("SRR191", "PRJNA910", "SINGLE")])
    marker = workflow.workspace / "conversion-started"
    workflow.env["TEST_PAUSE_CONVERT"] = str(marker)
    log = workflow.workspace / "interrupted.log"
    workflow.prepare_metadata()
    with log.open("w") as stream:
        process = subprocess.Popen(workflow.command("--keep-going"), cwd=REPO, env=workflow.env,
                                   stdout=stream, stderr=subprocess.STDOUT, start_new_session=True)
        try:
            deadline = time.monotonic() + 45
            while not marker.exists() and process.poll() is None and time.monotonic() < deadline:
                time.sleep(0.1)
            assert marker.exists(), log.read_text()
            os.killpg(process.pid, signal.SIGINT)
            assert process.wait(timeout=20) != 0
        finally:
            if process.poll() is None:
                os.killpg(process.pid, signal.SIGTERM)
                process.wait(timeout=10)
    assert (workflow.results / "download" / "sra" / "SRR191" / "SRR191.sra").is_file()
    del workflow.env["TEST_PAUSE_CONVERT"]
    workflow.run("--keep-going", "--rerun-incomplete")
    assert len(workflow.get_events("prefetch", "SRR191")) == 1
    assert len(workflow.get_events("fasterq-dump", "SRR191")) == 2
    assert workflow.group_status("PRJNA910__SE")[0]["status"] == "PASS"


def test_dry_run_and_rulegraph(workflow):
    workflow.rows([("SRR180", "PRJNA800", "SINGLE")])
    assert "prepare_metadata" in workflow.run("--dry-run")
    assert not workflow.get_events()
    workflow.run()
    # Seed completed checkpoint routes so the native graph reaches each level.
    targets = sorted(map(str, (workflow.results / "work" / "file-qc").glob("*/*.json")))
    targets += sorted(map(str, (workflow.results / "analysis").glob("*/*/status.json")))
    dot = workflow.run("--rulegraph", "dot", "--", "all", *targets)
    assert "digraph snakemake_dag" in dot
    for rule in ("retrieve_sra", "convert_fastq", "validate_fastq", "fastqc", "pimento_std", "pimento_atp",
                 "samba_analysis"):
        assert rule in dot


def test_local_r1_as_se_and_read_only_resume(workflow):
    raw = workflow.workspace / "raw"
    raw.mkdir()
    for run, parts in {"SRR104": {"_1":2}, "SRR106":{"_1":2,"_2":1},
                       "SRR102":{"_1":2,"_2":2}, "ERR501":{"":2}}.items():
        for suffix, reads in parts.items():
            (raw / f"{run}{suffix}.fastq.gz").write_bytes(gzip.compress(fastq_text(run,suffix,reads).encode(),mtime=0))
    original = {p.name:p.read_bytes() for p in raw.iterdir()}
    workflow.config["input"].update(mode="fastq", fastq_dir=str(raw), pair_policy="r1_as_se")
    workflow.save_config()
    workflow.rows([(run,"PRJNA777","SINGLE" if run=="ERR501" else "PAIRED")
                   for run in ("SRR104","SRR106","SRR102","ERR501")])
    workflow.run()
    assert not workflow.get_events("prefetch") and not workflow.get_events("fasterq-dump")
    assert not (workflow.results / "work/retrieve").exists()
    for run in ("SRR104","SRR106"):
        assert workflow.status(f"work/run-qc/{run}.json")["effective_layout"] == "SE"
        events = [event for event in workflow.get_events("pimento_std",run)
                  if not event["filename"].endswith("_2.fastq.gz")]
        assert len(events) == 2 and all(event["merged"] for event in events)
    assert workflow.group_status("PRJNA777__SE")[0]["status"] == "PASS"
    assert workflow.group_status("PRJNA777__PE")[0]["status"] == "PASS"
    count = len(workflow.get_events())
    workflow.run()
    assert len(workflow.get_events()) == count
    assert original == {p.name:p.read_bytes() for p in raw.iterdir()}


def test_metadata_failed_run_does_not_block_valid_run(workflow):
    workflow.rows([("SRR180","PRJNA800","SINGLE")])
    with Path(workflow.config["input"]["accessions"]).open("a") as stream:
        stream.write("invalid-run\n")
    workflow.run()
    failures = tsv(workflow.results / "reports/metadata_failures.tsv")
    assert failures[0]["status"] == "ERROR" and failures[0]["stage"] == "metadata"
    assert {row["run_accession"] for row in tsv(workflow.results / "reports/run_status.tsv")} == {"SRR180","invalid-run"}
    assert any(row["stage"] == "metadata" for row in tsv(workflow.results / "reports/failures.tsv"))
    assert workflow.group_status("PRJNA800__SE")[0]["status"] == "PASS"
