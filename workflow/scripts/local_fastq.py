"""Locate read-only local FASTQs using a directory or an explicit role map."""

import csv
from pathlib import Path

from common import record
from download import InvalidFastq, inspect_inventory, select_layout, validation_details

ROLES = {"SE", "R1", "R2", "ORPHAN"}
EXTENSIONS = (".fastq.gz", ".fq.gz")


def read_map(path):
    """Malformed table structure is a configuration error, not a sample failure."""
    path = Path(path).resolve(strict=True)
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        headers = reader.fieldnames or []
        if not {"run_accession", "role", "path"} <= set(headers) or len(set(headers)) != len(headers):
            raise ValueError("FASTQ map requires unique run_accession, role and path columns")
        rows = []
        for number, row in enumerate(reader, 2):
            if None in row or None in row.values():
                raise ValueError(f"{path}:{number}: malformed TSV row")
            file = Path(row["path"]).expanduser()
            row["path"] = str((file if file.is_absolute() else path.parent / file).absolute())
            rows.append(row)
    return rows


def identity(path):
    try:
        stat = path.stat()
        return (stat.st_dev, stat.st_ino)
    except OSError:
        return str(path.resolve())


def _directory_entries(run, directory):
    base = Path(directory).resolve()
    candidates = []
    for parent in (base, base / run):
        for suffix, role in (("", "SE"), ("_1", "R1"), ("_2", "R2")):
            for extension in EXTENSIONS:
                path = parent / f"{run}{suffix}{extension}"
                if path.exists():
                    candidates.append((role, path))
    has_mates = any(role in {"R1", "R2"} for role, _ in candidates)
    return [("ORPHAN" if role == "SE" and has_mates else role, path)
            for role, path in candidates]


def _entries_error(entries, physical=None):
    if not entries:
        return "No local FASTQ was found for the requested Run"
    roles = [role for role, _ in entries]
    if any(role not in ROLES for role in roles) or len(set(roles)) != len(roles):
        return "Invalid or duplicate FASTQ role; directory/map is ambiguous"
    if "SE" in roles and len(roles) != 1:
        return "An explicit SE file cannot be combined with mates or ORPHAN"
    if physical is None:
        physical = [identity(path) for _, path in entries]
    if len(set(physical)) != len(physical):
        return "Two FASTQ roles point to the same physical file"
    return ""


def observe_entries(entries):
    """A bounded observation of one Run, with no content reads or hashing."""
    observed = []
    for role, path in entries:
        path = Path(path)
        info = path.stat() if path.is_file() else None
        observed.append([role, str(path), str(path.resolve()),
                         [info.st_dev, info.st_ino, info.st_size,
                          info.st_mtime_ns, info.st_ctime_ns] if info else "missing"])
    return observed


def build_inventory(settings, allowed_runs):
    """Index requested files and physical ownership once in O(Runs + files)."""
    directory, mapping = settings.get("fastq_dir"), settings.get("fastq_map")
    if bool(directory) == bool(mapping):
        raise ValueError("Local FASTQ mode requires exactly one of fastq_dir or fastq_map")
    wanted = set(allowed_runs)
    by_run = {run: [] for run in sorted(wanted)}
    mapping_observed = observe_entries([("map", Path(mapping))]) if mapping else []
    if mapping:
        rows = read_map(mapping)
        if observe_entries([("map", Path(mapping))]) != mapping_observed:
            raise ValueError("Local FASTQ map changed while building the inventory; re-plan")
        for row in rows:
            if row["run_accession"] in wanted:
                by_run[row["run_accession"]].append((row["role"], Path(row["path"])))
    else:
        for run in by_run:
            by_run[run] = _directory_entries(run, directory)
    owners, result, physical_keys = {}, {}, {}
    for run, entries in by_run.items():
        try:
            observed = observe_entries(entries)
            # Use this exact observation for both ownership and worker identity.
            # A second stat here could bind ownership to an older inode.
            keys = [tuple(item[3][:2]) if item[3] != "missing" else item[2] for item in observed]
            error = _entries_error(entries, keys)
        except OSError as exc:
            observed, keys, error = [], [], str(exc)
        for key in keys:
            owners.setdefault(key, set()).add(run)
        physical_keys[run] = keys
        result[run] = {"entries": [[role, str(path)] for role, path in entries],
                       "error": error, "observed": observed, "mapping_observed": mapping_observed}
    for run, keys in physical_keys.items():
        if any(len(owners[key]) > 1 for key in keys):
            result[run]["error"] = "The same physical FASTQ is assigned to multiple requested Runs"
    return result


def locate(run, settings, allowed_runs):
    item = build_inventory(settings, allowed_runs)[run]
    if item["error"]:
        raise InvalidFastq(item["error"])
    return [(role, Path(path)) for role, path in item["entries"]]


def observation(run, settings, allowed_runs):
    """Track disappearance, symlink retargeting and changes without missing-input aborts."""
    try:
        item = build_inventory(settings, allowed_runs)[run]
        return item["error"] or item["observed"]
    except (InvalidFastq, OSError) as exc:
        return str(exc)


def validate_local(run, project, reported_layout, settings, output_root, allowed_runs, log, inventory=None):
    details = validation_details(reported_layout)
    details["source"] = "local"
    owner = Path(output_root).resolve()
    try:
        if inventory is None:
            entries = locate(run, settings, allowed_runs)
        else:
            if inventory["error"]:
                raise InvalidFastq(inventory["error"])
            entries = [(role, Path(path)) for role, path in inventory["entries"]]
            if settings.get("fastq_dir") and _directory_entries(run, settings["fastq_dir"]) != entries:
                raise InvalidFastq("Local FASTQ inventory changed after DAG planning; re-plan before validation")
            if settings.get("fastq_map") and observe_entries([("map", Path(settings["fastq_map"]))]) != inventory["mapping_observed"]:
                raise InvalidFastq("Local FASTQ map changed after DAG planning; re-plan before validation")
            if observe_entries(entries) != inventory["observed"]:
                raise InvalidFastq("Local FASTQ identity changed after DAG planning; re-plan before validation")
        present = []
        missing = []
        for role, path in entries:
            resolved = path.resolve()
            if resolved.is_relative_to(owner):
                raise InvalidFastq(f"Input overlaps the workflow's writable output directory: {path}")
            if not path.exists():
                missing.append({"role": role, "path": str(path)})
                continue
            if not path.is_file() or not any(str(path).endswith(ext) for ext in EXTENSIONS):
                raise InvalidFastq(f"Expected a compressed .fastq.gz or .fq.gz file: {path}")
            present.append((role, path))
        details["missing_files"] = missing
        if not present:
            raise InvalidFastq("All mapped FASTQ files are missing")
        actual, files = inspect_inventory(run, present)
        details.update(actual_layout=actual, files=files)
    except (InvalidFastq, OSError) as exc:
        details["actual_layout"] = "INCOMPLETE"
        return record("fastq_validation", "ERROR", "local_fastq_invalid_or_missing", log,
                      error_detail=str(exc), **details)
    status, reason, detail = select_layout(details, settings["pair_policy"])
    if details["missing_files"]:
        detail += " Missing mapped files: " + ", ".join(item["path"] for item in details["missing_files"])
    return record("fastq_validation", status, reason, log, error_detail=detail, **details)
