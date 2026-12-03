"""Batch isolation, immutable snapshots, controller ownership and resource locks."""
import importlib.util
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
import time

import pytest
import yaml

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "workflow/scripts"))
SPEC = importlib.util.spec_from_file_location("batch", REPO / "workflow/scripts/batch.py")
batch = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(batch)


@pytest.fixture
def setup(tmp_path):
    runs = tmp_path / "accessions.txt"
    runs.write_text("SRR101\nERR102\nSRR101\n")
    tool = tmp_path / "snakemake"
    tool.write_text("#!/usr/bin/env python3\nimport os,sys,time\nfrom pathlib import Path\n"
                    "Path('mock-command.txt').write_text(' '.join(sys.argv[1:]))\n"
                    "if os.environ.get('BATCH_MOCK_WAIT'): time.sleep(60)\n")
    tool.chmod(0o755)
    root = tmp_path / "results"
    arguments = ["--batch", "a", "--runs", str(runs), "--mode", "sra", "--results-root", str(root), "--snakemake", str(tool), "--no-conda"]
    return arguments, root, runs


def test_batch_snapshots_and_isolation(setup):
    args, root, runs = setup
    directory, manifest = batch.prepare(batch.parser().parse_args(args))
    assert directory == root / "a"
    assert manifest["run_count"] == 2
    config = yaml.safe_load((directory / "local.yaml").read_text())
    assert config["input"]["mode"] == "sra"
    assert config["output_dir"] == str(root / "a/workflow")
    assert config["input"]["accessions"] == str(root / "a/accessions.txt")
    assert "--directory" in batch.snakemake_command(directory, manifest)
    second = args.copy()
    second[1] = "b"
    other, settings = batch.prepare(batch.parser().parse_args(second))
    assert settings["site_lock"] == manifest["site_lock"]
    assert other / "workflow" != directory / "workflow"
    with pytest.raises(ValueError, match="already exists"):
        batch.prepare(batch.parser().parse_args(args))
    runs.write_text("DRR555\n")
    resumed, _ = batch.load_batch(batch.parser().parse_args(["--batch", "a", "--results-root", str(root), "--resume"]))
    assert batch.read_runs(resumed / "accessions.txt") == ["SRR101", "ERR102"]
    (resumed / "local.yaml").write_text("changed: true\n")
    with pytest.raises(ValueError, match="changed"):
        batch.load_batch(batch.parser().parse_args(["--batch", "a", "--results-root", str(root), "--resume"]))
    # Monitoring/stop ownership must remain inspectable after accidental edits.
    assert batch.load_batch(batch.parser().parse_args(["--batch", "a", "--results-root", str(root), "--status"]))[0] == resumed


def test_resume_detects_changed_executable_sources(setup, monkeypatch):
    args, root, _ = setup
    directory, _ = batch.prepare(batch.parser().parse_args(args))
    monkeypatch.setattr(batch, "source_identity", lambda repo: "changed")
    with pytest.raises(ValueError, match="Workflow source changed"):
        batch.load_batch(batch.parser().parse_args(["--batch", "a", "--results-root", str(root), "--resume"]))
    assert batch.load_batch(batch.parser().parse_args(["--batch", "a", "--results-root", str(root), "--status"]))[0] == directory


def test_accession_contract_matches_metadata(tmp_path):
    runs = tmp_path / "accessions.txt"
    runs.write_text("run_accession\nSRR1\ninvalid\nSRR1\n# comment\n")
    assert batch.read_runs(runs) == ["SRR1", "invalid"]
    runs.write_text("run_accession\tbioproject\nSRR1\tPRJNA1\n")
    with pytest.raises(ValueError, match="one Run per line"):
        batch.read_runs(runs)


def test_fastq_map_relative_paths_and_cache(setup, tmp_path):
    args, root, _ = setup
    args[args.index("sra")] = "fastq"
    (tmp_path / "reads.gz").write_bytes(b"preserved")
    mapping = tmp_path / "mapping.tsv"
    mapping.write_text("run_accession\trole\tpath\nSRR101\tSE\treads.gz\n")
    cache = tmp_path / "runs.tsv"
    cache.write_text("run_accession\tbioproject\tlibrary_layout\nSRR101\tPRJNA100\tSINGLE\n")
    args += ["--fastq-map", str(mapping), "--metadata-cache", str(cache), "--pair-policy", "r1_as_se"]
    directory, _ = batch.prepare(batch.parser().parse_args(args))
    config = yaml.safe_load((directory / "local.yaml").read_text())
    assert str(tmp_path / "reads.gz") in (directory / "fastq-map.tsv").read_text()
    assert (directory / "metadata.cache.tsv").read_bytes() == cache.read_bytes()
    assert config["input"]["pair_policy"] == "r1_as_se"
    assert (tmp_path / "reads.gz").read_bytes() == b"preserved"


def test_paths_and_existing_data_are_protected(setup, tmp_path):
    args, root, _ = setup
    with pytest.raises(ValueError):
        batch.batch_path(root, "../escape")
    root.mkdir()
    external = tmp_path / "external"
    external.mkdir()
    (root / "a").symlink_to(external, target_is_directory=True)
    with pytest.raises(ValueError, match="symlink"):
        batch.prepare(batch.parser().parse_args(args))
    (root / "a").unlink()
    (root / "a").mkdir()
    old = root / "a/old.fastq.gz"
    old.write_bytes(b"old-data")
    directory, _ = batch.prepare(batch.parser().parse_args(args + ["--attach-existing"]))
    assert old.read_bytes() == b"old-data"
    assert (directory / "workflow").is_dir()
    with pytest.raises(ValueError, match="replace"):
        batch.prepare(batch.parser().parse_args(args + ["--attach-existing"]))


def test_shared_lock_and_stale_process_protection(tmp_path):
    path = tmp_path / "site.lock"
    descriptor = batch.lock(path)
    try:
        with pytest.raises(RuntimeError, match="Another controller"):
            batch.lock(path)
        assert path.exists()
    finally:
        os.close(descriptor)
    descriptor = batch.lock(path)
    os.close(descriptor)
    wrong = {"pid": os.getpid(), "birth": "not-this-process", "command_identity": batch.command_identity(os.getpid()), "state": "RUNNING"}
    assert not batch.active(wrong)
    external = tmp_path / "target"
    external.write_text("keep")
    link = tmp_path / "link.lock"
    link.symlink_to(external)
    with pytest.raises(OSError):
        batch.lock(link)
    assert external.read_text() == "keep"


def test_foreground_dry_run_and_targeted_retry(setup):
    args, root, _ = setup
    assert batch.main(args + ["--dry-run"]) == 0
    directory = root / "a"
    assert "--dry-run" in (directory / "workflow/mock-command.txt").read_text()
    assert batch.read_json(directory / "controller.json")["state"] == "FINISHED"
    output = directory / "workflow/work/validate/SRR101.json"
    output.parent.mkdir(parents=True)
    output.write_text(json.dumps({"status": "ERROR", "run_accession": "SRR101"}))
    assert batch.retry_targets(directory, "SRR101:validate") == [str(output)]
    assert batch.main(["--batch", "a", "--results-root", str(root), "--retry", "SRR101:validate", "--dry-run"]) == 0
    log = (directory / "controller.log").read_text()
    assert '"--forcerun"' in log and str(output) in log
    output.write_text('{"status":"PASS"}')
    with pytest.raises(ValueError, match="No recorded"):
        batch.retry_targets(directory, "SRR101:validate")
    with pytest.raises(ValueError):
        batch.retry_targets(directory, "SRR101:pimento:../../outside")


def test_observed_status_and_missing_evidence(setup):
    args, root, _ = setup
    directory, manifest = batch.prepare(batch.parser().parse_args(args))
    path = directory / "workflow/work/run-qc/SRR101.json"
    path.parent.mkdir(parents=True)
    path.write_text('{"status":"REVIEW","run_accession":"SRR101"}')
    report = batch.status(directory, manifest)
    assert report["runs_total"] == 2
    assert report["stages"]["validation"]["completed"] == 0
    assert report["stages"]["run_qc"]["counts"] == {"REVIEW": 1}
    assert report["failed_or_review_runs"] == ["SRR101"]
    assert report["process_tree_rss_kib"] == 0
    assert report["disk"]["free_bytes"] > 0
    assert report["controller_state"] == "NOT_RUN"


def test_background_graceful_stop_and_resume(setup):
    args, root, _ = setup
    script = str(REPO / "workflow/scripts/batch.py")
    env = {**os.environ, "BATCH_MOCK_WAIT": "1"}
    start = subprocess.run([sys.executable, script, *args, "--background"], env=env, capture_output=True, text=True, timeout=15)
    assert start.returncode == 0, start.stderr
    control_path = root / "a/controller.json"
    deadline = time.monotonic() + 10
    while time.monotonic() < deadline:
        control = batch.read_json(control_path, {})
        if control.get("snakemake_pid"):
            break
        time.sleep(0.05)
    try:
        assert batch.active(control)
        with pytest.raises(RuntimeError, match="Another controller"):
            batch.main(["--batch", "a", "--results-root", str(root), "--resume", "--dry-run"])
        assert batch.active(batch.read_json(control_path))
        assert batch.main(["--batch", "a", "--results-root", str(root), "--stop"]) == 0
        deadline = time.monotonic() + 10
        while time.monotonic() < deadline and batch.read_json(control_path, {}).get("state") == "RUNNING":
            time.sleep(0.05)
        assert batch.read_json(control_path)["state"] == "STOPPED"
        assert (root / ".workflow-controller.lock").exists()
        assert batch.main(["--batch", "a", "--results-root", str(root), "--resume", "--dry-run"]) == 0
    finally:
        latest = batch.read_json(control_path)
        if batch.active(latest):
            os.kill(latest["pid"], signal.SIGINT)


def test_stop_does_not_signal_a_stale_or_unknown_process(setup, monkeypatch):
    args, root, _ = setup
    directory, _ = batch.prepare(batch.parser().parse_args(args))
    batch.atomic_json(directory / "controller.json", {"pid": os.getpid(), "state": "RUNNING", "birth": "wrong", "command_identity": "wrong"})
    sent = []
    monkeypatch.setattr(batch.os, "kill", lambda *args: sent.append(args))
    with pytest.raises(ValueError, match="No matching live controller"):
        batch.main(["--batch", "a", "--results-root", str(root), "--stop"])
    assert sent == []
    monkeypatch.setattr(batch, "birth", lambda pid: None)
    monkeypatch.setattr(batch, "command_identity", lambda pid: None)
    assert not batch.active({"pid": os.getpid(), "state": "RUNNING", "birth": None, "command_identity": None})


def test_metadata_retry_is_limited_to_reported_failure(setup):
    args, _, _ = setup
    directory, manifest = batch.prepare(batch.parser().parse_args(args))
    target = directory / "workflow/work/metadata/status.json"
    target.parent.mkdir(parents=True)
    target.write_text(json.dumps({"samples": [{"run_accession": "ERR102"}], "failures": [{"run_accession": "SRR101", "status": "ERROR"}]}))
    assert batch.retry_targets(directory, "SRR101:metadata") == [str(target)]
    with pytest.raises(ValueError, match="No recorded metadata"):
        batch.retry_targets(directory, "ERR102:metadata")
    assert batch.status(directory, manifest)["stages"]["metadata"]["counts"] == {"PASS": 1, "ERROR": 1}


def test_preflight_requires_observed_capacity(tmp_path, monkeypatch):
    spec = importlib.util.spec_from_file_location("preflight", REPO / "deploy/preflight.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    monkeypatch.setattr(module, "command", lambda argv, **kwargs: {"command": argv, "available": False})
    monkeypatch.setattr(module.os, "cpu_count", lambda: 8)
    monkeypatch.setattr(module.os, "sched_getaffinity", lambda pid: set(range(8)), raising=False)
    profile = tmp_path / "site/config.yaml"
    argv = ["preflight", "--results-root", str(tmp_path), "--write-profile", str(profile), "--cores", "4", "--mem-mb", "4000", "--pre-cpu", "2", "--samba-slots", "1", "--samba-threads", "2", "--download-slots", "1", "--conversion-slots", "1", "--validation-slots", "1", "--fastqc-slots", "1", "--pimento-slots", "1", "--require-available-cpus", "128"]
    monkeypatch.setattr(sys, "argv", argv)
    with pytest.raises(SystemExit):
        module.main()
    assert not profile.exists()


def test_exact_commit_deployment_refuses_existing_destination(tmp_path):
    source = tmp_path / "source"
    source.mkdir()
    (source / "README.md").write_text("synthetic deployment\n")
    subprocess.run(["git", "-C", str(source), "init", "--quiet"], check=True)
    subprocess.run(["git", "-C", str(source), "add", "README.md"], check=True)
    subprocess.run(["git", "-C", str(source), "-c", "user.name=Test", "-c", "user.email=test@example.invalid", "commit", "-qm", "fixture"], check=True)
    revision = subprocess.check_output(["git", "-C", str(source), "rev-parse", "HEAD"], text=True).strip()
    destination = tmp_path / "deployment"
    argv = ["bash", str(REPO / "deploy/deploy_commit.sh"), str(source), revision, str(destination)]
    result = subprocess.run(argv, text=True, capture_output=True)
    assert result.returncode == 0, result.stderr
    assert subprocess.check_output(["git", "-C", str(destination), "rev-parse", "HEAD"], text=True).strip() == revision
    assert subprocess.run(argv, capture_output=True).returncode != 0
    assert (destination / "README.md").read_text() == "synthetic deployment\n"


def test_control_symlink_cannot_target_another_batch(setup, tmp_path):
    args, root, _ = setup
    directory, _ = batch.prepare(batch.parser().parse_args(args))
    foreign = tmp_path / "foreign-controller.json"
    foreign.write_text('{"pid":1,"state":"RUNNING"}')
    (directory / "controller.json").symlink_to(foreign)
    with pytest.raises(ValueError, match="symlink"):
        batch.main(["--batch", "a", "--results-root", str(root), "--stop"])
    assert foreign.read_text() == '{"pid":1,"state":"RUNNING"}'


def load_preflight():
    spec = importlib.util.spec_from_file_location("preflight_test", REPO / "deploy/preflight.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_preflight_version_probes_are_isolated_and_use_existing_envs(tmp_path, monkeypatch):
    module = load_preflight()
    calls = []
    def probe(argv, cwd=None):
        calls.append((argv, cwd))
        (Path(cwd) / "all_standard_primer_proportions.txt").write_text("probe artifact")
        return {"command": argv, "returncode": 0, "output": "fixture version"}
    monkeypatch.setattr(module, "command", probe)
    result = module.environment_versions({"pimento": "primer-env", "fastqc": str(tmp_path / "env"), "samba": "software.yaml"}, tmp_path)
    assert result["pimento"]["versions"]["pimento"]["command"][:5] == ["conda", "run", "--no-capture-output", "--name", "primer-env"]
    assert "--prefix" in result["fastqc"]["versions"]["fastqc"]["command"]
    assert not result["samba"]["observed"]
    assert calls and all(not Path(cwd).exists() for _, cwd in calls)
    assert not (tmp_path / "all_standard_primer_proportions.txt").exists()


def test_preflight_filename_inventory_does_not_parse_fastq(tmp_path):
    module = load_preflight()
    runs = tmp_path / "accessions.txt"
    runs.write_text("SRR1\nSRR2\nERR3\nDRR4\nSRR1\n")
    reads = tmp_path / "fastq"
    reads.mkdir()
    for name in ("SRR1_1.fastq.gz", "SRR1_2.fastq.gz", "SRR1.fastq.gz", "SRR2_1.fastq.gz", "ERR3.fastq.gz", "SRR999.fastq.gz"):
        (reads / name).write_bytes(b"not-a-valid-gzip")
    result = module.inventory(runs, reads)
    assert result["unique_runs"] == 4
    assert result["fastq_files"] == 5
    assert result["filename_layout_counts"] == {"PE_WITH_ORPHAN": 1, "R1_ONLY": 1, "SE": 1}
    assert result["missing_or_ambiguous"][0]["run_accession"] == "DRR4"
    assert all(path.read_bytes() == b"not-a-valid-gzip" for path in reads.iterdir())


def test_batch_real_dag_fastq_dry_run_resume_and_retry(tmp_path):
    """Exercise the actual CLI/DAG with synthetic FASTQs and scientific tool doubles."""
    import gzip
    from mock_tools import fastq_text
    from test_workflow import Workflow
    assets = tmp_path / "assets"
    assets.mkdir()
    fixture = Workflow(assets)
    fixture.rows([("SRR101", "PRJNA100", "SINGLE"), ("SRR102", "PRJNA100", "PAIRED"),
                  ("SRR150", "PRJNA500", "SINGLE")])
    reads = tmp_path / "reads"
    reads.mkdir()
    for run, suffix in (("SRR101", ""), ("SRR102", "_1"), ("SRR102", "_2")):
        (reads / f"{run}{suffix}.fastq.gz").write_bytes(gzip.compress(fastq_text(run, suffix, 2).encode(), mtime=0))
    profile = tmp_path / "profile"
    profile.mkdir()
    (profile / "config.yaml").write_text(yaml.safe_dump({"cores": 8, "rerun-incomplete": True, "keep-going": True,
        "resources": {"pre_cpu": 4, "download_slots": 2, "conversion_slots": 1, "validation_slots": 2,
                      "fastqc_slots": 2, "pimento_slots": 2, "samba_slots": 2, "mem_mb": 64000}}))
    root = tmp_path / "batches"
    env = {**fixture.env, "AMPLICON_CONTROLLER_PYTHON": sys.executable}
    executable = Path(os.environ.get("SNAKEMAKE", str(Path(sys.executable).with_name("snakemake"))))
    if not executable.is_file():
        import shutil
        executable = shutil.which("snakemake")
    assert executable, "A real Snakemake installation is required for this DAG test"
    base = ["bash", str(REPO / "run_batch.sh"), "--batch", "tiny", "--results-root", str(root)]
    create = [*base, "--runs", fixture.config["input"]["accessions"], "--mode", "fastq", "--fastq-dir", str(reads),
              "--config", str(fixture.configfile), "--profile", str(profile), "--no-conda", "--snakemake", str(executable), "--dry-run"]
    def run(argv):
        result = subprocess.run(argv, cwd=REPO, env=env, capture_output=True, text=True, timeout=150)
        log = root / "tiny/controller.log"
        assert result.returncode == 0, result.stderr + (log.read_text() if log.exists() else "")
        return result
    run(create)
    assert not fixture.get_events()
    run([*base, "--resume"])
    work = root / "tiny/workflow"
    assert (work / ".snakemake").is_dir()
    decisions = json.loads((work / "work/run-qc/SRR101.json").read_text())
    assert decisions["status"] == "PASS"
    assert json.loads((work / "work/run-qc/SRR102.json").read_text())["status"] == "PASS"
    assert json.loads((work / "work/validate/SRR150.json").read_text())["status"] == "ERROR"
    assert not any(fixture.get_events(tool) for tool in ("prefetch", "vdb-validate", "fasterq-dump"))
    observed_events = fixture.get_events()
    run([*base, "--resume"])
    assert fixture.get_events() == observed_events
    (reads / "SRR150.fastq.gz").write_bytes(gzip.compress(fastq_text("SRR150", "", 2).encode(), mtime=0))
    run([*base, "--retry", "SRR150:validate"])
    assert json.loads((work / "work/run-qc/SRR150.json").read_text())["status"] == "PASS"
    # Recorded metadata failures map to prepare_metadata's output checkpoint.
    # The fixture cache resolves it without any network request.
    metadata_path = work / "work/metadata/status.json"
    metadata = json.loads(metadata_path.read_text())
    metadata["samples"] = [row for row in metadata["samples"] if row["run_accession"] != "SRR150"]
    metadata["failures"] = [{"run_accession": "SRR150", "status": "ERROR"}]
    metadata_path.write_text(json.dumps(metadata))
    run([*base, "--retry", "SRR150:metadata"])
    assert json.loads(metadata_path.read_text())["failures"] == []
    report = json.loads(run([*base, "--status"]).stdout)
    assert report["runs_total"] == 3 and report["stages"]["run_qc"]["counts"] == {"PASS": 3}


def test_batch_conversion_retry_reuses_retained_sra(tmp_path):
    from test_workflow import Workflow
    assets = tmp_path / "assets"
    assets.mkdir()
    fixture = Workflow(assets)
    fixture.rows([("SRR108", "PRJNA800", "SINGLE")])
    root = tmp_path / "batches"
    env = {**fixture.env, "AMPLICON_CONTROLLER_PYTHON": sys.executable}
    executable = os.environ.get("SNAKEMAKE", str(Path(sys.executable).with_name("snakemake")))
    base = ["bash", str(REPO / "run_batch.sh"), "--batch", "conversion", "--results-root", str(root)]
    directory = root / "conversion"
    def run(argv):
        result = subprocess.run(argv, cwd=REPO, env=env, capture_output=True, text=True, timeout=150)
        log = directory / "controller.log"
        assert result.returncode == 0, result.stderr + (log.read_text() if log.exists() else "")
    run([*base, "--runs", fixture.config["input"]["accessions"], "--mode", "sra", "--config", str(fixture.configfile),
         "--no-conda", "--snakemake", executable])
    work = directory / "workflow"
    archive = work / "download/sra/SRR108/SRR108.sra"
    assert archive.is_file()
    assert json.loads((work / "work/convert/SRR108.json").read_text())["status"] == "PASS"
    assert json.loads((work / "work/validate/SRR108.json").read_text())["status"] == "ERROR"
    quarantined = {str(path): path.read_bytes() for path in (work / "download/.failed").rglob("*.gz")}
    assert quarantined
    assert len(fixture.get_events("prefetch")) == 1
    # Fix only the isolated tool double; no workflow source or input snapshot changes.
    compressor = assets / "bin/gzip"
    compressor.unlink()
    compressor.write_text("#!/usr/bin/env python3\nimport gzip,sys\nfrom pathlib import Path\n"
                          "if '--version' in sys.argv: print('gzip 1.12'); sys.exit(0)\n"
                          "path=Path(sys.argv[-1])\npath.with_name(path.name+'.gz').write_bytes(gzip.compress(path.read_bytes(),mtime=0))\npath.unlink()\n")
    compressor.chmod(0o755)
    run([*base, "--retry", "SRR108:convert"])
    assert len(fixture.get_events("prefetch")) == 1
    assert len(fixture.get_events("fasterq-dump")) == 2
    assert json.loads((work / "work/run-qc/SRR108.json").read_text())["status"] == "PASS"
    assert not archive.exists()
    assert {str(path): path.read_bytes() for path in (work / "download/.failed").rglob("*.gz")} == quarantined
    with pytest.raises(ValueError, match="No recorded"):
        batch.retry_targets(directory, "SRR108:convert")


def test_audited_migration_target_resume_and_fingerprint_guard(setup):
    args, root, _ = setup
    directory, manifest = batch.prepare(batch.parser().parse_args(args))
    target = directory / 'workflow/work/fastqc/SRR101/SE.json'
    target.parent.mkdir(parents=True)
    target.write_text('{"stage":"fastqc","status":"ERROR","reason":"command_failed"}')
    ident = 'fastqc-compat-test'
    manifest['migration'] = {'id':ident, 'phase':'prepared', 'targets':[str(target)],
                             'target_hashes':{str(target):batch.digest(target)},
                             'runtime_source_cache':str(directory / 'migrations' / ident / 'source-cache')}
    add_migration_audit(directory, manifest)
    batch.atomic_json(directory / 'batch.json', manifest)
    resume = ['--batch','a','--results-root',str(root),'--resume']
    with pytest.raises(ValueError, match='prepared migration'):
        batch.main(resume)
    assert batch.main(resume + ['--migration',ident,'--dry-run']) == 0
    command = (directory / 'workflow/mock-command.txt').read_text()
    assert '--forcerun' in command and '-- all' in command and '--runtime-source-cache-path' in command
    assert batch.read_json(directory/'batch.json')['migration']['phase'] == 'prepared'
    # A completed repair is not forced again after interruption.
    repaired_fastqc(directory, target)
    assert batch.migration_targets(directory, manifest, ident) == []
    assert batch.main(resume + ['--migration',ident]) == 0
    assert '--forcerun' not in (directory/'workflow/mock-command.txt').read_text()
    assert batch.read_json(directory/'batch.json')['migration']['phase'] == 'attempted'
    assert batch.main(resume + ['--dry-run']) == 0
    config = directory/'local.yaml'
    config.write_text(config.read_text()+'\n# unapproved change\n')
    with pytest.raises(ValueError, match='configuration changed'):
        batch.main(resume + ['--migration',ident,'--dry-run'])


def test_migration_does_not_mark_unchanged_error_as_attempted(setup):
    args, root, _ = setup
    directory, manifest = batch.prepare(batch.parser().parse_args(args))
    target=directory/'workflow/work/fastqc/SRR101/R1.json'
    target.parent.mkdir(parents=True)
    target.write_text('{"status":"ERROR"}')
    ident='unchanged'
    manifest['migration']={'id':ident,'phase':'prepared','targets':[str(target)],
                          'target_hashes':{str(target):batch.digest(target)},
                          'runtime_source_cache':str(directory/'migrations'/ident/'source-cache')}
    add_migration_audit(directory, manifest)
    batch.atomic_json(directory/'batch.json',manifest)
    with pytest.raises(RuntimeError, match='remain unchanged'):
        batch.main(['--batch','a','--results-root',str(root),'--resume','--migration',ident])
    assert batch.read_json(directory/'batch.json')['migration']['phase']=='prepared'
    assert batch.read_json(directory/'controller.json')['state']=='ERROR'


def add_migration_audit(directory, manifest):
    audit = directory/'migrations'/manifest['migration']['id']/'audit.json'
    audit.parent.mkdir(parents=True,exist_ok=True)
    manifest['migration']['audit_path'] = str(audit)
    batch.atomic_json(audit, {'new_manifest':manifest})
    manifest['migration']['audit_sha256'] = batch.digest(audit)


def repaired_fastqc(directory, target):
    import zipfile
    reports = directory/'workflow/fastqc'/target.parent.name/target.stem
    reports.mkdir(parents=True,exist_ok=True)
    (reports/'reads_fastqc.html').write_text('<html>report</html>')
    with zipfile.ZipFile(reports/'reads_fastqc.zip','w') as archive:
        archive.writestr('reads_fastqc/summary.txt','PASS\tAdapter Content\treads.fastq.gz\n')
        archive.writestr('reads_fastqc/fastqc_data.txt','##FastQC\t0.13.0\n')
    target.write_text(json.dumps({'stage':'fastqc','status':'PASS','role':target.stem,
                                 'reason':'adapter_pass','adapter_status':'PASS','fastqc_version':'0.13.0',
                                 'report_directory':str(reports),
                                 'log_path':str(directory/'workflow/logs/fastqc'/target.parent.name/(target.stem+'.log'))}))


def test_migration_rejects_corrupt_changed_target_and_audit(setup):
    args, root, _ = setup
    directory, manifest = batch.prepare(batch.parser().parse_args(args))
    target=directory/'workflow/work/fastqc/SRR101/R1.json'
    target.parent.mkdir(parents=True)
    target.write_text('{"status":"ERROR"}')
    manifest['migration']={'id':'audit-check','phase':'prepared','targets':[str(target)],
                          'target_hashes':{str(target):batch.digest(target)},
                          'runtime_source_cache':str(directory/'migrations/audit-check/source-cache')}
    add_migration_audit(directory,manifest)
    target.write_text('{bad')
    with pytest.raises(ValueError,match='terminal record'):
        batch.migration_targets(directory,manifest,'audit-check')
    manifest['migration']['targets']=[]
    with pytest.raises(ValueError,match='no longer matches'):
        batch.migration_targets(directory,manifest,'audit-check')
