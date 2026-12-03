#!/usr/bin/env python3
"""Audit and migrate a stopped local-FASTQ batch for the FastQC 0.13 repair.

This narrowly scoped tool does not run scientific jobs, alter input FASTQs,
change resource settings, remove existing locks, or edit Snakemake provenance.
"""
from __future__ import annotations

import argparse
import ast
from contextlib import contextmanager
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import time
import uuid

import yaml

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "workflow/scripts"))
import batch as controller

PROC_ROOT = Path("/proc")
SCIENTIFIC_EXCEPTIONS = {"workflow/scripts/common.py", "workflow/scripts/screen.py", "workflow/envs/fastqc.yaml", "workflow/envs/pimento.yaml"}
OPERATIONAL_EXCEPTIONS = {"workflow/scripts/batch.py"}
DIAGNOSTIC = re.compile(r"(?:unknown|unrecognized|unrecognised|unsupported|unrecognized)\s+(?:command[- ]line\s+)?(?:option|argument)[^\n]*\bnoextract\b", re.I)
SHA_FUNCTION = '''
def sha256(path):
    value = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            value.update(block)
    return value.hexdigest()
'''
OLD_SHA_FUNCTION = '''
def sha256(path):
    with Path(path).open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()
'''
REASON = "FastQC 0.13.0 removed --noextract; Python 3.10 requires equivalent streaming SHA-256"


def now():
    return datetime.now(timezone.utc).isoformat()


def read(path):
    with Path(path).open(encoding="utf-8") as handle:
        return json.load(handle)


def digest(path):
    value = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for data in iter(lambda: handle.read(1024 * 1024), b""):
            value.update(data)
    return value.hexdigest()


def write(path, value):
    controller.atomic_json(Path(path), value)


def git(repo, *args):
    result = subprocess.run(["git", "-C", str(repo), *args], text=True, capture_output=True)
    if result.returncode:
        raise ValueError(f"Git check failed at {repo}: {result.stderr.strip()}")
    return result.stdout.strip()


def regular(path):
    path = Path(path)
    if path.is_symlink() or not path.is_file():
        raise ValueError(f"Expected a regular file, never a symlink: {path}")
    return path


def under(path, parent):
    return Path(path).resolve().is_relative_to(Path(parent).resolve())


def safe_tree(path):
    path = Path(path)
    if path.is_symlink():
        raise ValueError(f"Managed state may not be a symlink: {path}")
    if path.is_dir():
        for item in path.rglob("*"):
            if item.is_symlink() or not (item.is_file() or item.is_dir()):
                raise ValueError(f"Unsafe state entry: {item}")
    elif path.exists() and not path.is_file():
        raise ValueError(f"Unsupported state entry: {path}")


def snapshot_checks(batch, manifest):
    snapshots = manifest.get("snapshots")
    if not isinstance(snapshots, dict) or not {"accessions.txt", "local.yaml", "profile/config.yaml"} <= snapshots.keys():
        raise ValueError("Batch lacks the original input/configuration snapshot fingerprints")
    for name, expected in snapshots.items():
        path = batch / name
        if not under(path, batch) or digest(regular(path)) != expected:
            raise ValueError(f"Batch snapshot fingerprint mismatch: {name}")
    config = yaml.safe_load((batch / "local.yaml").read_text())
    profile = yaml.safe_load((batch / "profile/config.yaml").read_text())
    if config.get("input", {}).get("mode") != "fastq" or manifest.get("mode") != "fastq":
        raise ValueError("This migration only supports the local FASTQ input mode")
    if Path(config.get("output_dir", "")).resolve() != batch / "workflow":
        raise ValueError("Batch output_dir does not identify its isolated workflow directory")
    if profile.get("persistence-backend", "file") != "file" or profile.get("executor", "local") != "local":
        raise ValueError("This migration supports local execution and Snakemake file persistence only")
    return config, profile


def source_files(repo):
    return {str(path.relative_to(repo)): path for path in (repo / "workflow").rglob("*")
            if path.is_file() and (path.suffix in {".py", ".smk", ".yaml", ".yml"} or path.name == "Snakefile")} | {"run_batch.sh": repo / "run_batch.sh"}


def clean_commit(repo):
    if repo.is_symlink() or not repo.is_dir():
        raise ValueError(f"Expected an ordinary Git checkout: {repo}")
    if git(repo, "status", "--porcelain", "--untracked-files=all"):
        raise ValueError(f"Checkout has uncommitted or untracked changes: {repo}")
    for name, path in source_files(repo).items():
        regular(path)
        if not under(path, repo):
            raise ValueError(f"Executable source escapes checkout: {name}")
        result = subprocess.run(["git", "-C", str(repo), "show", f"HEAD:{name}"], capture_output=True)
        if result.returncode or result.stdout != path.read_bytes():
            raise ValueError(f"Executable source is not the exact tracked Git blob: {name}")
    return git(repo, "rev-parse", "HEAD")


def normalized_common(data):
    module = ast.parse(data)
    funcs = [node for node in module.body if isinstance(node, ast.FunctionDef) and node.name == "sha256"]
    if len(funcs) != 1:
        raise ValueError("Unknown SHA-256 helper structure")
    function = ast.dump(funcs[0], include_attributes=False)
    known = {ast.dump(ast.parse(source).body[0], include_attributes=False) for source in (OLD_SHA_FUNCTION, SHA_FUNCTION)}
    if function not in known:
        raise ValueError("SHA-256 implementation is outside the reviewed equivalent patch")
    module.body.remove(funcs[0])
    return ast.dump(module, include_attributes=False)


def normalized_screen(data):
    module = ast.parse(data)
    removed = 0
    for node in ast.walk(module):
        if isinstance(node, ast.List) and node.elts and isinstance(node.elts[0], ast.Constant) and node.elts[0].value == "fastqc":
            kept = [item for item in node.elts if not (isinstance(item, ast.Constant) and item.value == "--noextract")]
            removed += len(node.elts) - len(kept)
            node.elts = kept
    if removed > 1:
        raise ValueError("Unexpected number of FastQC option occurrences")
    return ast.dump(module, include_attributes=False)


def environment_upgrade(old, new, package, previous, current):
    old = yaml.safe_load(old)
    new = yaml.safe_load(new)
    if not isinstance(old, dict) or not isinstance(new, dict):
        return False
    dependencies = list(old.get("dependencies", []))
    old_pin, new_pin = f"{package}={previous}", f"{package}={current}"
    if dependencies.count(old_pin) != 1:
        return False
    old["dependencies"] = [new_pin if item == old_pin else item for item in dependencies]
    return old == new


def compatible_sources(old_repo, new_repo, config):
    old, new = source_files(old_repo), source_files(new_repo)
    if old.keys() != new.keys():
        raise ValueError("Executable workflow file inventory changed outside this narrow migration")
    changes = []
    for name in old:
        previous, current = old[name].read_text(), new[name].read_text()
        if previous == current:
            continue
        if name in OPERATIONAL_EXCEPTIONS:
            if current != (REPO / name).read_text():
                raise ValueError("New controller differs from the reviewed controller accompanying this migration tool")
            reason = "reviewed batch-controller migration support; no scientific rule change"
        elif name == "workflow/scripts/common.py" and normalized_common(previous) == normalized_common(current):
            reason = "equivalent streaming SHA-256 for Python 3.10"
        elif name == "workflow/scripts/screen.py" and normalized_screen(previous) == normalized_screen(current):
            if "--noextract" in [node.value for node in ast.walk(ast.parse(current)) if isinstance(node, ast.Constant) and isinstance(node.value, str)]:
                raise ValueError("New FastQC wrapper still contains --noextract")
            reason = "remove only the unsupported FastQC command argument; PIMENTO and parser unchanged"
        elif name == "workflow/envs/fastqc.yaml" and environment_upgrade(previous, current, "fastqc", "0.11.8", "0.13.0"):
            reason = "FastQC default recipe changes to 0.13.0; other dependencies unchanged"
        elif name == "workflow/envs/pimento.yaml" and environment_upgrade(previous, current, "seqkit", "2.10.1", "2.14.0"):
            override = config.get("environments", {}).get("pimento", "")
            if not override or override.endswith((".yaml", ".yml")):
                raise ValueError("SeqKit recipe changes would rerun PIMENTO; safe reuse requires the unchanged existing named/prefix PIMENTO environment")
            reason = "unused default SeqKit recipe changes; unchanged existing PIMENTO environment override is retained"
        else:
            raise ValueError(f"Unreviewed scientific/source change: {name}")
        changes.append({"path": name, "old_sha256": digest(old[name]), "new_sha256": digest(new[name]), "reason": reason})
    if yaml.safe_load((new_repo / "workflow/envs/fastqc.yaml").read_text())["dependencies"].count("fastqc=0.13.0") != 1:
        raise ValueError("New checkout does not pin FastQC 0.13.0")
    return changes


def ancestors():
    result = {os.getpid()}
    pid = os.getppid()
    while pid and pid not in result:
        result.add(pid)
        try:
            pid = int((PROC_ROOT / str(pid) / "stat").read_text().rsplit(")", 1)[1].split()[1])
        except (OSError, ValueError, IndexError):
            break
    return result


def processes_using(roots):
    if not PROC_ROOT.is_dir():
        raise ValueError("Stopping evidence requires Linux /proc; refusing an unverified host")
    excluded = ancestors()
    roots = [Path(path).resolve() for path in roots]
    matches = []
    for process in PROC_ROOT.iterdir():
        if not process.name.isdecimal() or int(process.name) in excluded:
            continue
        try:
            if process.stat().st_uid != os.getuid():
                continue
            argv = (process / "cmdline").read_bytes().replace(b"\0", b" ").decode(errors="replace")
            if not argv:  # Kernel threads and exited/zombie processes have no active command.
                continue
            cwd = Path(os.readlink(process / "cwd")).resolve()
            if any(str(root) in argv or cwd.is_relative_to(root) for root in roots):
                matches.append({"pid": int(process.name), "cwd": str(cwd), "command": argv})
        except FileNotFoundError:
            continue  # Process exited during the observation.
        except (OSError, ValueError) as error:
            raise ValueError(f"Cannot establish whether same-user process {process.name} is stopped: {error}") from error
    return matches


def stopped(batch, old_repo, new_repo):
    control = batch / "controller.json"
    if control.exists() and controller.active(read(regular(control))):
        raise ValueError("The batch controller is still active; request a safe stop and wait")
    matches = processes_using((batch / "workflow", old_repo, new_repo))
    if matches:
        raise ValueError("Batch/source processes are still active: " + json.dumps(matches, ensure_ascii=False))


@contextmanager
def locked_batch(batch, manifest):
    descriptors = []
    native = []
    lockdir = batch / "workflow/.snakemake/locks"
    created_dir = not lockdir.exists()
    try:
        site = Path(manifest["site_lock"])
        if not site.is_absolute():
            raise ValueError("The recorded site lock must be an absolute path")
        descriptors.append(controller.lock(site))
        descriptors.append(controller.lock(batch / ".controller.lock"))
        safe_tree(lockdir)
        if lockdir.exists() and any(lockdir.iterdir()):
            raise ValueError("Existing native Snakemake locks must be investigated; none were removed")
        lockdir.mkdir(parents=True, exist_ok=True)
        # File-persistence lock protocol used by pinned Snakemake 9.27.0. Include
        # absolute and relative shared checkpoint keys so native controllers see it.
        paths = {batch / "workflow/work/metadata/status.json"}
        paths.update((batch / "workflow/work").rglob("*.json"))
        keys = sorted({str(path) for path in paths} | {str(path.relative_to(batch / "workflow")) for path in paths})
        content = "\n".join(keys) + "\n"
        for kind in ("input", "output"):
            path = lockdir / f"0.{kind}.lock"
            with path.open("x") as stream:
                stream.write(content)
            native.append((path, content))
        yield
        for path, expected in native:
            if path.read_text() != expected:
                raise ValueError("Native migration lock changed concurrently")
    finally:
        for path, expected in native:
            if path.is_file() and not path.is_symlink() and path.read_text() == expected:
                path.unlink()  # Only this invocation's locks, never an old lock.
        if created_dir and lockdir.is_dir() and not any(lockdir.iterdir()):
            lockdir.rmdir()
        for descriptor in reversed(descriptors):
            os.close(descriptor)


def selected_fastqc(batch):
    work = batch / "workflow"
    selected = []
    states = sorted((work / "work/fastqc").glob("*/*.json"))
    for state in states:
        data = read(regular(state))
        if data.get("stage") != "fastqc":
            raise ValueError(f"Unrecognized FastQC status schema: {state}")
        if data.get("status") in {"PASS", "REVIEW"} and data.get("fastqc_version") != "0.13.0":
            raise ValueError(f"Cannot reuse {state}: result is FastQC {data.get('fastqc_version')!r}, not 0.13.0")
        if data.get("status") != "ERROR":
            continue
        log = Path(data.get("log_path", ""))
        expected_log = work / "logs/fastqc" / state.parent.name / f"{state.stem}.log"
        if log.resolve() != expected_log.resolve() or not under(log, work / "logs/fastqc"):
            raise ValueError(f"Unexpected FastQC log path: {state}")
        if not log.exists():
            continue
        lines = regular(log).read_text(errors="replace").splitlines()
        # A recorded command containing --noextract does not identify its failure.
        if not any(DIAGNOSTIC.search(line) for line in lines if not line.lstrip().startswith("$")):
            continue
        selected.append({"status": str(state), "status_sha256": digest(state), "log": str(log),
                         "reports": str(work / "fastqc" / state.parent.name / state.stem),
                         "run_accession": state.parent.name, "role": state.stem})
    return selected


def git_marker(repo):
    return Path(git(repo, "rev-parse", "--absolute-git-dir")) / "amplicon-batch-migration.json"


def source_clock(old_repo, new_repo, batch):
    clocks = []
    for name, previous in source_files(old_repo).items():
        if not (name.endswith((".py", ".smk")) or name.endswith("Snakefile")):
            continue
        target = new_repo / name
        before = previous.stat()
        if before.st_mtime_ns > time.time_ns():
            raise ValueError(f"Original script has a future timestamp: {previous}")
        clocks.append({"path": name, "source_sha256": digest(target), "old_mtime_ns": before.st_mtime_ns,
                       "old_atime_ns": before.st_atime_ns, "new_original_mtime_ns": target.stat().st_mtime_ns,
                       "new_original_atime_ns": target.stat().st_atime_ns,
                       "reason": "unchanged executable semantics, except explicitly forced FastQC targets and equivalent SHA-256"})
    # Do not mask a rerun which was already due under the previous shared script.
    script_time = (old_repo / "workflow/scripts/screen.py").stat().st_mtime_ns
    work = batch / "workflow"
    retained = list((work / "work/pimento").rglob("*.json"))
    if (work / "work/pimento-version.json").exists():
        retained.append(work / "work/pimento-version.json")
    for output in retained:
        if output.stat().st_mtime_ns <= script_time:
            raise ValueError(f"Old screen.py is newer than retained output; cannot suppress an existing code rerun: {output}")
    return clocks


def probe_fastqc(config, manifest, new_repo):
    """Verify existing executables; default recipes remain native Conda deployments."""
    override = config.get("environments", {}).get("fastqc", "")
    command = ["fastqc", "--version"]
    if manifest.get("deploy_conda"):
        if not override or override.endswith((".yaml", ".yml")):
            recipe = Path(override) if override else new_repo / "workflow/envs/fastqc.yaml"
            data = yaml.safe_load(regular(recipe).read_text())
            if "fastqc=0.13.0" not in data.get("dependencies", []):
                raise ValueError("Configured FastQC recipe does not pin 0.13.0")
            return {"mode":"pinned_recipe", "recipe":str(recipe), "recipe_sha256":digest(recipe),
                    "note":"Native Snakemake will deploy this recipe; no environment was installed by migration"}
        command = ["conda", "run", "--prefix" if "/" in override else "--name", override, *command]
    with tempfile.TemporaryDirectory(prefix="amplicon-version-") as scratch:
        result = subprocess.run(command, cwd=scratch, capture_output=True, text=True, timeout=30)
    output = result.stdout + result.stderr
    if result.returncode or not re.search(r"FastQC\s+v?0\.13\.0(?:\s|$)", output):
        raise ValueError(f"Existing FastQC must be 0.13.0 before migration: {output.strip()}")
    return {"mode":"observed_executable", "command":command, "exit_code":result.returncode,
            "version_output":output.strip()}


def analysis_controls(batch):
    return sorted({str(path.relative_to(batch)) for name in ("status.json", "runtime.json")
                   for path in (batch / "workflow/analysis").glob(f"*/*/{name}")})


def plan(batch, new_repo):
    batch = batch.resolve(strict=True)
    new_repo = new_repo.resolve(strict=True)
    regular(batch / "batch.json")
    manifest = read(batch / "batch.json")
    if manifest.get("migration"):
        raise ValueError("Batch already has migration state; resume it explicitly or roll it back")
    old_repo = Path(manifest["repo"])
    if old_repo.resolve() == new_repo:
        raise ValueError("Use a separate, dedicated upgrade checkout; never migrate in place")
    if under(new_repo, batch / "workflow"):
        raise ValueError("Upgrade checkout cannot be inside managed workflow outputs")
    config, profile = snapshot_checks(batch, manifest)
    old_commit = clean_commit(old_repo)
    new_commit = clean_commit(new_repo)
    if manifest.get("workflow_commit") != old_commit or controller.source_identity(old_repo) != manifest.get("workflow_source_sha256"):
        raise ValueError("Old Git commit/source fingerprint differs from the initialized batch")
    if git_marker(new_repo).exists():
        raise ValueError("Upgrade checkout was already assigned to a batch migration; use a fresh checkout")
    changes = compatible_sources(old_repo, new_repo, config)
    selected = selected_fastqc(batch)
    if not selected:
        raise ValueError("No FastQC ERROR has a verified noextract option diagnostic; nothing to migrate")
    clocks = source_clock(old_repo, new_repo, batch)
    statuses = sorted((batch / "workflow/work/validate").glob("*.json"))
    return {"batch": str(batch), "old_repo": str(old_repo), "new_repo": str(new_repo),
            "old_commit": old_commit, "new_commit": new_commit, "old_source_sha256": controller.source_identity(old_repo),
            "new_source_sha256": controller.source_identity(new_repo), "reason": REASON,
            "source_changes": changes, "source_clock": clocks, "selected": selected,
            "preserved_validation_count": len(statuses), "validation_hashes": {str(path): digest(path) for path in statuses},
            "profile_sha256": digest(batch / "profile/config.yaml"), "local_config_sha256": digest(batch / "local.yaml"),
            "resources": profile, "old_manifest": manifest, "fastqc_runtime": probe_fastqc(config, manifest, new_repo)}


def backup_roots(batch, selection):
    roots = ["batch.json", "controller.json", "workflow/work", "workflow/reports", "workflow/logs",
             "workflow/.snakemake/metadata", "workflow/.snakemake/incomplete"]
    roots.extend(analysis_controls(batch))
    roots.extend(str(Path(item["reports"]).relative_to(batch)) for item in selection)
    return sorted(set(roots))


def copy_path(source, target):
    target.parent.mkdir(parents=True, exist_ok=True)
    if source.is_dir():
        shutil.copytree(source, target, copy_function=shutil.copy2)
    else:
        shutil.copy2(source, target)


def inventory(root):
    result = {}
    for path in sorted(root.rglob("*")):
        if path.is_file():
            info = path.stat()
            result[str(path.relative_to(root))] = {"sha256": digest(path), "bytes": info.st_size, "mtime_ns": info.st_mtime_ns}
    return result


def apply(batch, new_repo):
    baseline = read(regular(batch / "batch.json"))
    with locked_batch(batch, baseline):
        proposal = plan(batch, new_repo)
        stopped(batch, Path(proposal["old_repo"]), new_repo)
        identifier = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ-") + uuid.uuid4().hex[:8]
        directory = batch / "migrations" / identifier
        if directory.parent.is_symlink():
            raise ValueError("Migration history directory may not be a symlink")
        directory.mkdir(parents=True)
        backup = directory / "backup"
        backup.mkdir()
        roots = backup_roots(batch, proposal["selected"])
        for name in roots:
            path = batch / name
            safe_tree(path)
            if path.exists():
                copy_path(path, backup / name)
        backed = inventory(backup)
        for name, entry in backed.items():
            if digest(batch / name) != entry["sha256"]:
                raise ValueError(f"State changed during backup: {name}")
        for name in proposal["validation_hashes"]:
            if digest(name) != proposal["validation_hashes"][name]:
                raise ValueError("Validation status changed during migration preparation")
        marker = git_marker(new_repo)
        with marker.open("x") as stream:
            json.dump({"batch": str(batch), "migration_id": identifier, "new_commit": proposal["new_commit"]}, stream)
        changed_clock = []
        try:
            for item in proposal["source_clock"]:
                target = new_repo / item["path"]
                if digest(target) != item["source_sha256"]:
                    raise ValueError("Upgrade source changed during migration")
                os.utime(target, ns=(item["old_atime_ns"], item["old_mtime_ns"]))
                changed_clock.append(item)
            stopped(batch, Path(proposal["old_repo"]), new_repo)
            manifest = dict(proposal["old_manifest"])
            manifest.update(repo=str(new_repo), workflow_commit=proposal["new_commit"], workflow_source_sha256=proposal["new_source_sha256"])
            manifest["migration"] = {"id": identifier, "audit_path": str(directory / "audit.json"),
                                     "backup_path": str(backup), "phase": "prepared",
                                     "targets": [item["status"] for item in proposal["selected"]],
                                     "target_hashes": {item["status"]: item["status_sha256"] for item in proposal["selected"]},
                                     "runtime_source_cache": str(directory / "source-cache")}
            audit = {**proposal, "id": identifier, "created_at": now(), "backup_roots": roots,
                     "backup_files": backed, "new_manifest": manifest,
                     "notes": ["Native rerun triggers remain enabled", "No scientific job was executed", "Original FASTQs and signed analysis directories were not modified"]}
            write(directory / "audit.json", audit)
            manifest["migration"]["audit_sha256"] = digest(directory / "audit.json")
            write(batch / "batch.json", manifest)
        except BaseException:
            for item in changed_clock:
                os.utime(new_repo / item["path"], ns=(item["new_original_atime_ns"], item["new_original_mtime_ns"]))
            # Backup/audit remain for diagnosis; only the uncommitted checkout assignment is released.
            marker.unlink(missing_ok=True)
            raise
        return {"migration_id": identifier, "phase": "prepared", "audit_path": str(directory / "audit.json"),
                "targets": manifest["migration"]["targets"], "new_commit": proposal["new_commit"],
                "message": "No jobs started. Inspect the audit and run the explicit migration dry-run before resuming."}


def rollback(batch, identifier):
    if not re.fullmatch(r"[0-9]{8}T[0-9]{6}Z-[a-f0-9]{8}", identifier):
        raise ValueError("Invalid migration identifier")
    manifest = read(regular(batch / "batch.json"))
    migration = manifest.get("migration", {})
    if migration.get("id") != identifier:
        raise ValueError("Requested migration is not the batch's current migration")
    with locked_batch(batch, manifest):
        directory = batch / "migrations" / identifier
        safe_tree(directory / "backup")
        audit_path = regular(directory / "audit.json")
        if digest(audit_path) != migration.get("audit_sha256"):
            raise ValueError("Migration audit fingerprint mismatch")
        audit = read(audit_path)
        expected = audit["new_manifest"]
        current = json.loads(json.dumps(manifest))
        current["migration"].pop("audit_sha256", None)
        current["migration"].pop("attempted_at", None)
        if current["migration"].get("phase") not in {"prepared", "attempted", "rolling_back"}:
            raise ValueError("Unknown migration execution phase")
        current["migration"]["phase"] = "prepared"
        if current != expected:
            raise ValueError("Current migrated manifest no longer matches the audit")
        snapshot_checks(batch, manifest)
        new_repo, old_repo = Path(audit["new_repo"]), Path(audit["old_repo"])
        if clean_commit(new_repo) != audit["new_commit"] or controller.source_identity(new_repo) != audit["new_source_sha256"]:
            raise ValueError("Migrated source fingerprint mismatch")
        if clean_commit(old_repo) != audit["old_commit"] or controller.source_identity(old_repo) != audit["old_source_sha256"]:
            raise ValueError("Original source is no longer available unchanged for rollback")
        stopped(batch, old_repo, new_repo)
        backup = directory / "backup"
        if inventory(backup) != audit["backup_files"]:
            raise ValueError("Migration backup fingerprint or timestamps changed")
        archive = directory / ("rollback-archive-" + uuid.uuid4().hex)
        archive.mkdir()
        # Persist a fail-closed gate before restoring any state. A retry repeats
        # restoration from the immutable backup and archives partially restored state.
        manifest["migration"]["phase"] = "rolling_back"
        write(batch / "batch.json", manifest)
        roots = sorted(set(audit["backup_roots"]) | set(analysis_controls(batch)))
        for name in roots:
            if name == "batch.json":
                continue
            current_path, saved = batch / name, backup / name
            if not under(current_path, batch) or not under(saved, backup):
                raise ValueError("Rollback path escaped its owned state directory")
            safe_tree(current_path)
            if current_path.exists():
                target = archive / name
                target.parent.mkdir(parents=True, exist_ok=True)
                current_path.rename(target)
            if saved.exists():
                copy_path(saved, current_path)
        # Keep the new/blocked manifest until all other states are restored.
        shutil.copy2(batch / "batch.json", archive / "batch.json")
        journal = {"restored_at": now(), "archive":str(archive), "restored_commit":audit["old_commit"],
                   "phase":"ready_to_restore_manifest", "note":"Signed analysis data directories are retained; raw FASTQs were not changed"}
        write(directory / "rollback.json", journal)
        temporary = batch / (".restore-manifest-" + uuid.uuid4().hex)
        try:
            shutil.copy2(backup / "batch.json", temporary)
            os.replace(temporary, batch / "batch.json")
        finally:
            temporary.unlink(missing_ok=True)
        journal.update(phase="rolled_back", rolled_back_at=now())
        try:
            write(directory / "rollback.json", journal)
        except OSError:
            pass  # The restored original manifest is the transaction commit record.
        return {"migration_id":identifier, "phase":"rolled_back", "archive":str(archive), "restored_commit":audit["old_commit"]}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("plan", "apply", "rollback"))
    parser.add_argument("--batch-dir", required=True, type=Path)
    parser.add_argument("--new-repo", type=Path, default=REPO)
    parser.add_argument("--migration-id")
    args = parser.parse_args(argv)
    batch = args.batch_dir.expanduser().resolve(strict=True)
    if args.action == "rollback":
        if not args.migration_id:
            parser.error("rollback requires --migration-id")
        result = rollback(batch, args.migration_id)
    elif args.action == "apply":
        result = apply(batch, args.new_repo.expanduser().resolve(strict=True))
    else:
        manifest = read(regular(batch / "batch.json"))
        with locked_batch(batch, manifest):
            result = plan(batch, args.new_repo.expanduser().resolve(strict=True))
            stopped(batch, Path(result["old_repo"]), Path(result["new_repo"]))
    print(json.dumps(result, indent=2, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (ValueError, RuntimeError, OSError) as error:
        print(f"migration: {error}", file=sys.stderr)
        sys.exit(2)
