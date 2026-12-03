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


def locate(run, settings, allowed_runs):
    directory, mapping = settings.get("fastq_dir"), settings.get("fastq_map")
    if bool(directory) == bool(mapping):
        raise ValueError("Local FASTQ mode requires exactly one of fastq_dir or fastq_map")
    if mapping:
        rows = read_map(mapping)
        selected = [row for row in rows if row["run_accession"] == run]
        real_paths = {identity(Path(row["path"])) for row in selected}
        conflicts = [row for row in rows if row["run_accession"] in allowed_runs
                     and row["run_accession"] != run and identity(Path(row["path"])) in real_paths]
        if conflicts:
            raise InvalidFastq("The same physical FASTQ is assigned to multiple requested Runs")
        entries = [(row["role"], Path(row["path"])) for row in selected]
    else:
        base = Path(directory).resolve()
        # Do not recurse into other Runs, batches or workflow output directories.
        candidates = []
        for parent in (base, base / run):
            for suffix, role in (("", "SE"), ("_1", "R1"), ("_2", "R2")):
                candidates.extend((role, parent / f"{run}{suffix}{ext}") for ext in EXTENSIONS
                                  if (parent / f"{run}{suffix}{ext}").exists())
        has_mates = any(role in {"R1", "R2"} for role, _ in candidates)
        entries = [("ORPHAN" if role == "SE" and has_mates else role, path)
                   for role, path in candidates]
    if not entries:
        raise InvalidFastq("No local FASTQ was found for the requested Run")
    roles = [role for role, _ in entries]
    if any(role not in ROLES for role in roles) or len(set(roles)) != len(roles):
        raise InvalidFastq("Invalid or duplicate FASTQ role; directory/map is ambiguous")
    if "SE" in roles and len(roles) != 1:
        raise InvalidFastq("An explicit SE file cannot be combined with mates or ORPHAN")
    physical = [identity(path) for _, path in entries]
    if len(set(physical)) != len(physical):
        raise InvalidFastq("Two FASTQ roles point to the same physical file")
    if directory and any(path.is_symlink() or (path.exists() and path.stat().st_nlink > 1)
                         for _, path in entries):
        for other in set(allowed_runs) - {run}:
            for parent in (base, base / other):
                for suffix in ("", "_1", "_2"):
                    for ext in EXTENSIONS:
                        candidate = parent / f"{other}{suffix}{ext}"
                        if candidate.is_file() and identity(candidate) in physical:
                            raise InvalidFastq("The same physical FASTQ is assigned to multiple requested Runs")
    return entries


def observation(run, settings, allowed_runs):
    """Track disappearance, symlink retargeting and changes without missing-input aborts."""
    try:
        entries = locate(run, settings, allowed_runs)
        return [(role, str(path), str(path.resolve()),
                 (path.stat().st_dev, path.stat().st_ino, path.stat().st_size,
                  path.stat().st_mtime_ns, path.stat().st_ctime_ns) if path.is_file() else "missing")
                for role, path in entries]
    except (InvalidFastq, OSError) as exc:
        return str(exc)


def validate_local(run, project, reported_layout, settings, output_root, allowed_runs, log):
    details = validation_details(reported_layout)
    details["source"] = "local"
    owner = Path(output_root).resolve()
    try:
        entries = locate(run, settings, allowed_runs)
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
