#!/usr/bin/env python3
"""Create immutable batch inputs and supervise one native Snakemake controller."""
from __future__ import annotations

import argparse
from collections import Counter
import csv
from datetime import datetime, timezone
import fcntl
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import signal
import subprocess
import sys
import time
import uuid

import yaml

from fetch_metadata import read_accessions

REPO = Path(__file__).resolve().parents[2]
RUN = re.compile(r"[SED]RR[0-9]+\Z")
STATES = {"PASS", "ERROR", "REVIEW", "PENDING", "NOT_RUN"}


def stamp():
    return datetime.now(timezone.utc).isoformat()


def read_json(path, default=None):
    try:
        return json.loads(Path(path).read_text())
    except (OSError, ValueError):
        return default


def atomic_json(path, data):
    path = Path(path)
    temporary = path.with_name(f".{path.name}.{uuid.uuid4().hex}.tmp")
    with temporary.open("x") as out:
        json.dump(data, out, indent=2)
        out.write("\n")
        out.flush()
        os.fsync(out.fileno())
    os.replace(temporary, path)


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def source_identity(repo):
    """Fingerprint executable workflow sources without logs, caches or documentation."""
    repo = Path(repo)
    files = [path for path in (repo / "workflow").rglob("*")
             if path.is_file() and (path.suffix in {".py", ".smk", ".yaml", ".yml"} or path.name == "Snakefile")]
    files.append(repo / "run_batch.sh")
    value = hashlib.sha256()
    for path in sorted(files):
        value.update(str(path.relative_to(repo)).encode() + b"\0" + path.read_bytes() + b"\0")
    return value.hexdigest()


def inside(path, parent):
    return Path(path).resolve().is_relative_to(Path(parent).resolve())


def path_at(value, base):
    path = Path(value).expanduser()
    return str((path if path.is_absolute() else base / path).resolve())


def merge(base, override):
    for key, value in override.items():
        if isinstance(value, dict) and isinstance(base.get(key), dict):
            merge(base[key], value)
        else:
            base[key] = value
    return base


def load_yaml(path):
    value = yaml.safe_load(Path(path).read_text())
    if not isinstance(value, dict):
        raise ValueError(f"Expected a YAML mapping: {path}")
    return value


def batch_path(root, name):
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,79}", name) or name in {".", ".."}:
        raise ValueError("Batch name must be a simple identifier, not a path")
    path = Path(root).expanduser().resolve() / name
    if path.is_symlink() or path.resolve().parent != Path(root).expanduser().resolve():
        raise ValueError("Batch directory may not be a symlink")
    return path


def read_runs(path):
    # Preserve the workflow's single-column contract and per-entry error handling.
    return read_accessions(path)


def prepare(args):
    if not args.runs or not args.mode:
        raise ValueError("A new batch requires --runs and --mode sra|fastq")
    if args.mode == "fastq" and bool(args.fastq_dir) == bool(args.fastq_map):
        raise ValueError("FASTQ mode requires exactly one of --fastq-dir and --fastq-map")
    if args.mode == "sra" and (args.fastq_dir or args.fastq_map):
        raise ValueError("FASTQ paths are only valid in FASTQ mode")
    batch = batch_path(args.results_root, args.batch)
    work = batch / "workflow"
    if batch.exists() and not args.attach_existing:
        raise ValueError("Batch directory already exists; use --resume, a new batch, or --attach-existing")
    reserved = ("workflow", "batch.json", "local.yaml", "accessions.txt", "profile", "metadata.cache.tsv", "fastq-map.tsv", ".controller.lock", "controller.json", "controller.log")
    for name in reserved:
        if (batch / name).exists() or (batch / name).is_symlink():
            raise ValueError(f"Refusing to replace an existing batch path: {batch / name}")
    runs = read_runs(args.runs)
    settings = load_yaml(REPO / "config/config.yaml")
    # Defaults are repository-relative; site overrides are relative to their YAML file.
    for key in ("source", "reference"):
        if settings.get("samba", {}).get(key):
            settings["samba"][key] = path_at(settings["samba"][key], REPO)
    if args.config:
        override = load_yaml(args.config)
        for key in ("source", "reference"):
            if override.get("samba", {}).get(key):
                override["samba"][key] = path_at(override["samba"][key], Path(args.config).resolve().parent)
        if override.get("metadata", {}).get("cache"):
            override["metadata"]["cache"] = path_at(override["metadata"]["cache"], Path(args.config).resolve().parent)
        for key, value in override.get("environments", {}).items():
            if "/" in value or value.endswith((".yaml", ".yml")):
                override["environments"][key] = path_at(value, Path(args.config).resolve().parent)
        merge(settings, override)
    profile_arg = Path(args.profile).expanduser().resolve() if args.profile else REPO / "profiles/local"
    profile = load_yaml(profile_arg / "config.yaml" if profile_arg.is_dir() else profile_arg)
    mode = {"mode": args.mode, "accessions": str(batch / "accessions.txt"), "fastq_dir": "", "fastq_map": "", "pair_policy": args.pair_policy or settings.get("input", {}).get("pair_policy", "review")}
    mapping = None
    if args.fastq_dir:
        original = Path(args.fastq_dir).expanduser().resolve(strict=True)
        if not original.is_dir() or inside(original, work):
            raise ValueError("FASTQ input directory must be outside the managed workflow directory")
        mode["fastq_dir"] = str(original)
    if args.fastq_map:
        source = Path(args.fastq_map).resolve(strict=True)
        with source.open(newline="") as stream:
            reader = csv.DictReader(stream, delimiter="\t")
            if not {"run_accession", "role", "path"} <= set(reader.fieldnames or []):
                raise ValueError("FASTQ map requires run_accession, role and path columns")
            mapping = list(reader)
            for row in mapping:
                row["path"] = path_at(row["path"], source.parent)
                if inside(row["path"], work):
                    raise ValueError("FASTQ mapping points into managed workflow outputs")
        mode["fastq_map"] = str(batch / "fastq-map.tsv")
    cache_path = args.metadata_cache or settings.get("metadata", {}).get("cache")
    cache = Path(cache_path).expanduser().resolve(strict=True).read_bytes() if cache_path else None
    settings.pop("samples", None)
    settings["input"] = mode
    settings["output_dir"] = str(work)
    settings.setdefault("metadata", {"cache": "", "timeout": 30, "retries": 3})
    # Cache input is an explicit immutable snapshot, not another input mode.
    settings["metadata"]["cache"] = str(batch / "metadata.cache.tsv") if cache is not None else ""
    batch.parent.mkdir(parents=True, exist_ok=True)
    if not batch.exists():
        batch.mkdir()
    work.mkdir()
    (batch / "profile").mkdir()
    (batch / "accessions.txt").write_text("\n".join(runs) + "\n")
    if cache is not None:
        (batch / "metadata.cache.tsv").write_bytes(cache)
    if mapping is not None:
        with (batch / "fastq-map.tsv").open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=["run_accession", "role", "path"], delimiter="\t", extrasaction="ignore", lineterminator="\n")
            writer.writeheader()
            writer.writerows(mapping)
    (batch / "local.yaml").write_text(yaml.safe_dump(settings, sort_keys=False))
    (batch / "profile/config.yaml").write_text(yaml.safe_dump(profile, sort_keys=False))
    snapshots = ["accessions.txt", "local.yaml", "profile/config.yaml"]
    snapshots += [name for name in ("metadata.cache.tsv", "fastq-map.tsv") if (batch / name).exists()]
    try:
        revision = subprocess.check_output(["git", "-C", str(REPO), "rev-parse", "HEAD"], text=True, stderr=subprocess.DEVNULL).strip()
    except subprocess.CalledProcessError:
        revision = "unversioned"
    manifest = {"batch": args.batch, "created_at": stamp(), "repo": str(REPO), "workflow_commit": revision, "workflow_source_sha256": source_identity(REPO), "run_count": len(runs), "mode": args.mode,
                "site_lock": str(Path(args.site_lock).expanduser().resolve()) if args.site_lock else str(batch.parent / ".workflow-controller.lock"),
                "snakemake": shutil.which(args.snakemake) or path_at(args.snakemake, Path.cwd()),
                "deploy_conda": not args.no_conda, "snapshots": {name: digest(batch / name) for name in snapshots}}
    atomic_json(batch / "batch.json", manifest)
    return batch, manifest


def load_batch(args):
    batch = batch_path(args.results_root, args.batch)
    for name in ("batch.json", "controller.json", "controller.log", ".controller.lock", "workflow/.snakemake"):
        if (batch / name).is_symlink():
            raise ValueError(f"Batch control path may not be a symlink: {name}")
    manifest = read_json(batch / "batch.json")
    if not manifest or manifest.get("batch") != args.batch:
        raise ValueError("No initialized batch found")
    if not (args.status or args.stop):
        if manifest.get("migration", {}).get("phase") == "rolling_back":
            raise ValueError("Migration rollback is in progress; finish rollback before resuming")
        if manifest.get("migration"):
            verify_migration_audit(batch, manifest)
        for name, expected in manifest["snapshots"].items():
            path = batch / name
            if not inside(path, batch) or path.is_symlink() or digest(path) != expected:
                raise ValueError(f"Batch input/configuration changed: {name}; create a new batch")
        if source_identity(manifest["repo"]) != manifest.get("workflow_source_sha256"):
            raise ValueError("Workflow source changed since initialization; restore the recorded version or create a new batch")
    if (batch / "workflow").is_symlink() or not (batch / "workflow").is_dir():
        raise ValueError("Unsafe or missing workflow working directory")
    return batch, manifest


def birth(pid):
    try:
        raw = Path(f"/proc/{pid}/stat").read_text().rsplit(")", 1)[1].split()
        return "linux:" + raw[19]
    except (OSError, IndexError):
        try:
            result = subprocess.run(["ps", "-p", str(pid), "-o", "lstart="], text=True, capture_output=True)
            return result.stdout.strip() or None
        except OSError:
            return None


def command_identity(pid):
    try:
        raw = Path(f"/proc/{pid}/cmdline").read_bytes()
    except OSError:
        try:
            raw = subprocess.run(["ps", "-p", str(pid), "-o", "command="], capture_output=True).stdout.strip()
        except OSError:
            return None
    return hashlib.sha256(raw).hexdigest() if raw else None


def active(control):
    return bool(control and control.get("pid") and control.get("birth") and control.get("command_identity") and control.get("state") == "RUNNING" and birth(control["pid"]) == control["birth"] and command_identity(control["pid"]) == control["command_identity"])


def lock(path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fd = os.open(path, os.O_CREAT | os.O_RDWR | getattr(os, "O_NOFOLLOW", 0), 0o600)
    try:
        fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except OSError:
        os.close(fd)
        raise RuntimeError(f"Another controller holds {path}; wait for it to exit. Never delete the lock.")
    return fd


def retry_targets(batch, value):
    parts = value.split(":")
    run, stage = parts[:2] if len(parts) >= 2 else ("", "")
    if not RUN.fullmatch(run) or run not in read_runs(batch / "accessions.txt"):
        raise ValueError("Retry format: RUN:stage[:role[:mode]], for a Run in this batch")
    if stage == "metadata":
        path = batch / "workflow/work/metadata/status.json"
        failures = read_json(path, {}).get("failures", [])
        if not any(row.get("run_accession") == run for row in failures):
            raise ValueError("No recorded metadata failure for this Run")
        return [str(path)]
    stems = {"download": "retrieve", "convert": "convert", "validate": "validate", "qc": "run-qc"}
    if stage in stems:
        targets = [batch / f"workflow/work/{stems[stage]}/{run}.json"]
    elif stage in {"fastqc", "pimento"}:
        folder = batch / f"workflow/work/{stage}/{run}"
        role = parts[2] if len(parts) > 2 else "*"
        mode = parts[3] if len(parts) > 3 else "*"
        if role not in {"*", "R1", "R2", "SE", "ORPHAN"} or mode not in {"*", "merged", "unmerged", "rc_merged", "atp"}:
            raise ValueError("Invalid retry role or detection mode")
        targets = sorted(folder.glob(f"{role}.json" if stage == "fastqc" else f"{role}/{mode}.json"))
    elif stage == "samba":
        targets = []
        for plan in (batch / "workflow/work/projects").glob("*.json"):
            for group in (read_json(plan, {}).get("groups") or {}).values():
                if any(item["run_accession"] == run for item in group["members"]):
                    targets.append(batch / f"workflow/analysis/{group['analysis_group']}/{group['signature']}/status.json")
    else:
        raise ValueError("Retry stage must be metadata, download, convert, validate, fastqc, pimento, qc or samba")
    selected = [str(path) for path in targets if inside(path, batch / "workflow") and read_json(path, {}).get("status") in {"ERROR", "PENDING", "REVIEW"}]
    if not selected and stage == "convert":
        # A command can finish successfully while its compressed output fails
        # validation and is quarantined. Reuse its owned retained SRA directly.
        work = batch / "workflow"
        root = work / "download"
        validation = read_json(work / f"work/validate/{run}.json", {})
        retrieval = read_json(work / f"work/retrieve/{run}.json", {})
        conversion = read_json(targets[0], {})
        archive = Path(retrieval.get("sra_path", ""))
        owner = read_json(root / f"sra/{run}/.workflow-owner.json", {})
        if (conversion.get("status") == "PASS" and validation.get("status") in {"ERROR", "REVIEW"}
                and validation.get("source") == "converted" and retrieval.get("status") == "PASS"
                and retrieval.get("source") == "sra" and archive.is_file() and not archive.is_symlink()
                and inside(archive, root / "sra" / run)
                and owner == {"run_accession": run, "owner": str(root.resolve())}
                and not (root / "fastq" / run).exists() and not (root / ".converted" / run).exists()):
            selected = [str(targets[0])]
    if not selected:
        raise ValueError("No recorded ERROR/PENDING/REVIEW outputs matched the retry")
    return selected


def snakemake_command(batch, manifest):
    command = [manifest["snakemake"], "--snakefile", str(Path(manifest["repo"]) / "workflow/Snakefile"), "--directory", str(batch / "workflow"),
               "--profile", str(batch / "profile"), "--configfile", str(batch / "local.yaml")]
    if manifest["deploy_conda"]:
        command += ["--software-deployment-method", "conda"]
    return command


def verify_migration_audit(batch, manifest):
    migration = manifest["migration"]
    identifier = migration.get("id", "")
    if not re.fullmatch(r"[A-Za-z0-9_-]+", identifier):
        raise ValueError("Invalid migration identifier")
    audit = Path(migration.get("audit_path", ""))
    expected_path = batch / "migrations" / identifier / "audit.json"
    if audit != expected_path or audit.is_symlink() or not inside(audit, expected_path.parent):
        raise ValueError("Unsafe migration audit path")
    if digest(audit) != migration.get("audit_sha256"):
        raise ValueError("Migration audit fingerprint mismatch")
    evidence = read_json(audit)
    current = json.loads(json.dumps(manifest))
    current["migration"].pop("audit_sha256", None)
    current["migration"].pop("attempted_at", None)
    if current["migration"]["phase"] not in {"prepared", "attempted"}:
        raise ValueError("Unknown migration phase")
    current["migration"]["phase"] = "prepared"
    if not evidence or current != evidence.get("new_manifest"):
        raise ValueError("Migrated manifest no longer matches its audit")


def migration_targets(batch, manifest, migration_id):
    """Force only unchanged pre-upgrade failures; completed repairs survive resume."""
    verify_migration_audit(batch, manifest)
    migration = manifest.get("migration", {})
    if migration.get("id") != migration_id or migration.get("phase") not in {"prepared", "attempted"}:
        raise ValueError("No matching prepared/attempted migration for this batch")
    targets = []
    for value in migration.get("targets", []):
        path = Path(value)
        relative = path.relative_to(batch / "workflow/work/fastqc")
        if len(relative.parts) != 2 or not RUN.fullmatch(relative.parts[0]) or relative.name not in {
            "R1.json", "R2.json", "SE.json", "ORPHAN.json"
        } or path.is_symlink() or not inside(path, batch / "workflow/work/fastqc"):
            raise ValueError("Unsafe migration FastQC target")
        if value not in migration["target_hashes"]:
            raise ValueError("Migration target has no recorded original fingerprint")
        if not path.exists() or digest(path) == migration["target_hashes"][value]:
            targets.append(str(path))
        else:
            result = read_json(path)
            if not isinstance(result, dict) or result.get("stage") != "fastqc" or result.get("role") != path.stem or result.get("status") not in {"PASS", "REVIEW", "ERROR"}:
                raise ValueError(f"Changed migration target is not a complete FastQC terminal record: {path}")
            expected_log = batch / "workflow/logs/fastqc" / path.parent.name / (path.stem + ".log")
            expected_reports = batch / "workflow/fastqc" / path.parent.name / path.stem
            if result.get("log_path") != str(expected_log) or result.get("report_directory") != str(expected_reports):
                raise ValueError(f"Changed FastQC record has inconsistent output identity: {path}")
            if result["status"] in {"PASS", "REVIEW"}:
                from screen import parse_fastqc
                parsed = parse_fastqc(expected_reports)
                if parsed["fastqc_version"] != "0.13.0" or result.get("fastqc_version") != "0.13.0" or parsed["adapter_status"] != result.get("adapter_status") or (result["status"] == "PASS") != (parsed["adapter_status"] == "PASS"):
                    raise ValueError(f"Changed FastQC record does not match complete 0.13.0 reports: {path}")
            elif result.get("reason") not in {"command_failed", "incomplete_or_invalid_report"} or not result.get("error_detail"):
                raise ValueError(f"Changed FastQC ERROR has no complete failure evidence: {path}")
    return targets


def execute(batch, manifest, args):
    descriptors = []
    child = None
    interrupted = False
    if (batch / "controller.log").is_symlink():
        raise ValueError("Controller log may not be a symlink")
    control = {"pid": os.getpid(), "birth": birth(os.getpid()), "command_identity": command_identity(os.getpid()), "state": "RUNNING", "started_at": stamp(), "token": args._token, "dry_run": args.dry_run}
    if not control["birth"] or not control["command_identity"]:
        raise RuntimeError("Cannot establish safe controller process identity on this host")
    def stop(signum, frame):
        nonlocal interrupted
        interrupted = True
        # Signal only the fresh session created for this controller's direct child.
        if child is not None and child.poll() is None and os.getpgid(child.pid) == child.pid:
            os.killpg(child.pid, signal.SIGINT)
    old_handlers = {}
    try:
        descriptors.append(lock(manifest["site_lock"]))
        descriptors.append(lock(batch / ".controller.lock"))
        atomic_json(batch / "controller.json", control)
        for sig in (signal.SIGINT, signal.SIGTERM):
            old_handlers[sig] = signal.signal(sig, stop)
        command = snakemake_command(batch, manifest)
        migration = manifest.get("migration", {})
        if migration:
            cache = Path(migration["runtime_source_cache"])
            if not inside(cache, batch / "migrations" / migration["id"]):
                raise ValueError("Unsafe migration source cache path")
            command += ["--runtime-source-cache-path", str(cache / uuid.uuid4().hex)]
        command += ["--dry-run"] if args.dry_run else []
        if args.retry:
            targets = retry_targets(batch, args.retry)
            # Keep downstream consumers in the same DAG as forced checkpoints.
            # A separate target-only invocation can leave old decisions current.
            command += ["--forcerun", *targets, "--", "all", *targets]
        if args.migration:
            targets = migration_targets(batch, manifest, args.migration)
            if targets:
                command += ["--forcerun", *targets, "--", "all", *targets]
        commands = [command]
        with (batch / "controller.log").open("a", buffering=1) as log:
            for argv in commands:
                if interrupted:
                    break
                log.write(json.dumps({"time": stamp(), "command": argv}) + "\n")
                child = subprocess.Popen(argv, cwd=batch / "workflow", stdin=subprocess.DEVNULL, stdout=log, stderr=subprocess.STDOUT, start_new_session=True, pass_fds=tuple(descriptors))
                control["snakemake_pid"] = child.pid
                atomic_json(batch / "controller.json", control)
                returncode = child.wait()
                log.write(json.dumps({"time": stamp(), "exit_code": returncode}) + "\n")
                if returncode:
                    break
            else:
                returncode = 0
        returncode = 130 if interrupted else returncode
        if not returncode and args.migration and not args.dry_run:
            if migration_targets(batch, manifest, args.migration):
                raise RuntimeError("Original FastQC migration failures remain unchanged; inspect controller.log")
            # An attempted repair can produce a new scientific ERROR or REVIEW.
            # This records execution, not scientific success.
            manifest["migration"].update(phase="attempted", attempted_at=stamp())
            atomic_json(batch / "batch.json", manifest)
        control.update(state="STOPPED" if interrupted else ("FINISHED" if returncode == 0 else "ERROR"), exit_code=returncode, finished_at=stamp())
        atomic_json(batch / "controller.json", control)
        return returncode
    except BaseException as error:
        if descriptors and read_json(batch / "controller.json", {}).get("token") == control["token"]:
            control.update(state="ERROR", error=str(error), finished_at=stamp())
            atomic_json(batch / "controller.json", control)
        raise
    finally:
        for sig, old in old_handlers.items():
            signal.signal(sig, old)
        for fd in descriptors:
            os.close(fd)


def observe_processes(control):
    if not active(control):
        return []
    try:
        result = subprocess.run(["ps", "-axo", "pid=,ppid=,%cpu=,rss=,args="], text=True, capture_output=True)
    except OSError:
        return None
    if result.returncode:
        return None
    records = {}
    for line in result.stdout.splitlines():
        values = line.split(None, 4)
        if len(values) != 5:
            continue
        try:
            pid, ppid = map(int, values[:2])
            records[pid] = {"pid": pid, "ppid": ppid, "cpu_percent": float(values[2]), "rss_kib": int(values[3]), "command": values[4]}
        except ValueError:
            continue
    selected = {control["pid"]}
    while True:
        expanded = selected | {pid for pid, row in records.items() if row["ppid"] in selected}
        if expanded == selected:
            break
        selected = expanded
    return [row for pid, row in records.items() if pid in selected]


def status(batch, manifest):
    control = read_json(batch / "controller.json", {})
    processes = observe_processes(control)
    work = batch / "workflow"
    stages = {}
    issues = set()
    for stage, pattern in {"validation": "work/validate/*.json", "fastqc": "work/fastqc/*/*.json", "pimento": "work/pimento/*/*/*.json", "run_qc": "work/run-qc/*.json"}.items():
        counts = Counter()
        for path in work.glob(pattern):
            record = read_json(path, {})
            counts[record.get("status", "UNREADABLE")] += 1
            if record.get("status") in {"ERROR", "REVIEW"}:
                candidate = record.get("run_accession")
                if candidate:
                    issues.add(candidate)
        stages[stage] = {"completed": sum(counts[s] for s in ("PASS", "ERROR", "REVIEW")), "counts": dict(counts), "unit": "Run" if stage in {"validation", "run_qc"} else "FASTQ/mode" if stage == "pimento" else "FASTQ"}
    metadata = read_json(work / "work/metadata/status.json", {})
    metadata_counts = Counter({"PASS": len(metadata.get("samples", []))})
    for failure in metadata.get("failures", []):
        metadata_counts[failure.get("status", "ERROR")] += 1
        if failure.get("run_accession"):
            issues.add(failure["run_accession"])
    stages["metadata"] = {"completed": sum(metadata_counts[s] for s in ("PASS", "ERROR", "REVIEW")), "counts": dict(metadata_counts), "unit": "Run"}
    groups = []
    for plan in work.glob("work/projects/*.json"):
        for group in (read_json(plan, {}).get("groups") or {}).values():
            directory = work / "analysis" / group["analysis_group"] / group["signature"]
            result = read_json(directory / "status.json", {})
            runtime = read_json(directory / "runtime.json", {})
            running = bool(runtime.get("state") == "RUNNING" and runtime.get("pid") and runtime.get("process_start") is not None and birth(runtime["pid"]) == "linux:" + str(runtime["process_start"]))
            if not running:
                running = any(group["signature"] in process["command"] and "samba_analysis" in process["command"] for process in (processes or []))
            state = "RUNNING" if running else result.get("status", "READY")
            groups.append({"analysis_group": group["analysis_group"], "signature": group["signature"], "state": state})
    disk = shutil.disk_usage(work)
    return {"batch": manifest["batch"], "observed_at": stamp(), "runs_total": manifest["run_count"],
            "controller_state": "RUNNING" if active(control) else control.get("state", "NOT_RUN") if control.get("state") != "RUNNING" else "NOT_RUNNING",
            "controller": control, "stages": stages, "failed_or_review_runs": sorted(issues), "analysis_groups": groups,
            "analysis_counts": dict(Counter(g["state"] for g in groups)),
            "processes": processes, "process_tree_cpu_percent": sum(p["cpu_percent"] for p in processes) if processes is not None else None,
            "process_tree_rss_kib": sum(p["rss_kib"] for p in processes) if processes is not None else None,
            "cpu_note": "ps lifetime CPU percentage summed over observed descendants; RSS may count shared pages more than once",
            "disk": {"total_bytes": disk.total, "used_bytes": disk.used, "free_bytes": disk.free}}


def parser():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--batch", required=True)
    p.add_argument("--results-root", default="results")
    p.add_argument("--runs")
    p.add_argument("--mode", choices=("sra", "fastq"))
    p.add_argument("--fastq-dir")
    p.add_argument("--fastq-map")
    p.add_argument("--metadata-cache")
    p.add_argument("--pair-policy", choices=("review", "r1_as_se"))
    p.add_argument("--config")
    p.add_argument("--profile")
    p.add_argument("--site-lock", help="Shared absolute lock path when multiple results roots share one host budget")
    p.add_argument("--snakemake", default="snakemake")
    p.add_argument("--no-conda", action="store_true", help="Use executables on PATH, not automatic environment deployment")
    p.add_argument("--attach-existing", action="store_true", help="Create a workflow subdirectory in an existing batch without any reserved paths")
    action = p.add_mutually_exclusive_group()
    action.add_argument("--resume", action="store_true")
    action.add_argument("--status", action="store_true")
    action.add_argument("--stop", action="store_true")
    action.add_argument("--retry", metavar="RUN:STAGE[:ROLE[:MODE]]")
    p.add_argument("--migration", metavar="ID", help="Resume an audited compatibility migration and retry its original FastQC failures")
    p.add_argument("--dry-run", action="store_true")
    p.add_argument("--background", action="store_true")
    p.add_argument("--_execute", action="store_true", help=argparse.SUPPRESS)
    p.add_argument("--_token", default="", help=argparse.SUPPRESS)
    return p


def main(argv=None):
    args = parser().parse_args(argv)
    if args.migration and not (args.resume or args._execute):
        raise ValueError("--migration requires --resume")
    if args.migration and args.retry:
        raise ValueError("Use either --migration or --retry")
    existing = args.resume or args.status or args.stop or args.retry or args._execute
    if (args.stop or args.status) and (args.background or args.dry_run):
        raise ValueError("--status/--stop cannot be combined with --background or --dry-run")
    if existing and any((args.runs, args.mode, args.fastq_dir, args.fastq_map, args.metadata_cache, args.config, args.profile, args.pair_policy, args.site_lock, args.attach_existing, args.no_conda, args.snakemake != "snakemake")):
        raise ValueError("Existing batches use immutable input/configuration snapshots; use a new batch for changes")
    batch, manifest = load_batch(args) if existing else prepare(args)
    pending = manifest.get("migration", {})
    if pending.get("phase") == "prepared" and not (args.status or args.stop) and args.migration != pending["id"]:
        raise ValueError(f"Batch has a prepared migration; inspect its audit and use --resume --migration {pending['id']}")
    if args.status:
        print(json.dumps(status(batch, manifest), indent=2))
        return 0
    if args.stop:
        control = read_json(batch / "controller.json", {})
        if not active(control):
            raise ValueError("No matching live controller; no signal was sent and no lock was removed")
        if hasattr(os, "pidfd_open") and hasattr(signal, "pidfd_send_signal"):
            fd = os.pidfd_open(control["pid"])
            try:
                if not active(control):
                    raise ValueError("Controller identity changed; no signal was sent")
                signal.pidfd_send_signal(fd, signal.SIGINT)
            finally:
                os.close(fd)
        else:
            os.kill(control["pid"], signal.SIGINT)
        print("Requested graceful stop of the verified batch controller. Wait for --status before resuming.")
        return 0
    if args.background and not args._execute:
        if active(read_json(batch / "controller.json", {})):
            raise RuntimeError("This batch already has a live controller")
        token = uuid.uuid4().hex
        command = [sys.executable, str(Path(__file__).resolve()), "--batch", args.batch, "--results-root", str(batch.parent), "--_execute", "--_token", token]
        if args.dry_run:
            command.append("--dry-run")
        if args.retry:
            command += ["--retry", args.retry]
        if args.migration:
            command += ["--migration", args.migration]
        if (batch / "controller.log").is_symlink():
            raise ValueError("Controller log may not be a symlink")
        with (batch / "controller.log").open("a") as log:
            process = subprocess.Popen(command, stdin=subprocess.DEVNULL, stdout=log, stderr=subprocess.STDOUT, start_new_session=True)
        deadline = time.monotonic() + 5
        while time.monotonic() < deadline:
            control = read_json(batch / "controller.json", {})
            if control.get("token") == token:
                print(json.dumps({"batch": args.batch, "pid": process.pid, "log": str(batch / "controller.log")}))
                return 0
            if process.poll() is not None:
                raise RuntimeError(f"Background controller did not start; inspect {batch / 'controller.log'}")
            time.sleep(0.05)
        raise RuntimeError("Background start not confirmed; inspect controller.log and --status before retrying")
    args._token = args._token or uuid.uuid4().hex
    return execute(batch, manifest, args)


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (ValueError, RuntimeError, OSError) as error:
        print(f"batch: {error}", file=sys.stderr)
        sys.exit(2)
