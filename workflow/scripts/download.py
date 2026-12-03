"""Retrieve each Run, convert it into split-3 FASTQs, and validate the files."""

import fcntl
import gzip
import os
import shutil
import subprocess
import tempfile
import zlib
from contextlib import contextmanager
from pathlib import Path

from common import command, read_json, record, sha256, write_json


class InvalidFastq(ValueError):
    """The source is present but cannot be accepted for analysis."""


def file_metadata(path):
    observed = path.stat()
    return {
        "bytes": observed.st_size,
        "mtime_ns": observed.st_mtime_ns,
        "ctime_ns": observed.st_ctime_ns,
        "inode": observed.st_ino,
        "device": observed.st_dev,
    }


def fastq_reads(path):
    """Read through the gzip footer and check the four-line FASTQ records."""
    reads = 0
    try:
        with gzip.open(path, "rb") as fastq:
            for header in fastq:
                sequence = fastq.readline().rstrip(b"\r\n")
                separator = fastq.readline()
                quality = fastq.readline().rstrip(b"\r\n")
                if (
                    not header.startswith(b"@")
                    or not header[1:].strip()
                    or not separator.startswith(b"+")
                    or not sequence
                    or len(sequence) != len(quality)
                ):
                    raise InvalidFastq(f"{path}: malformed FASTQ record {reads + 1}")
                reads += 1
    except (gzip.BadGzipFile, EOFError, zlib.error) as exc:
        raise InvalidFastq(f"{path}: invalid gzip data: {exc}") from exc
    if not reads:
        raise InvalidFastq(f"{path}: empty FASTQ")
    return reads


def inspect_fastqs(run, directory, published_at=None):
    """Return the observed layout and independently verified file fingerprints."""
    files = {path.name: path for path in directory.glob("*.fastq.gz")}
    plain, r1, r2 = (f"{run}{suffix}.fastq.gz" for suffix in ("", "_1", "_2"))
    if not files or set(files) - {plain, r1, r2}:
        raise InvalidFastq(f"{directory}: expected split-3 FASTQ names, found {sorted(files)}")

    single = set(files) == {plain}
    roles = {plain: "SE" if single else "ORPHAN", r1: "R1", r2: "R2"}
    return inspect_inventory(run, [(roles[name], path) for name, path in sorted(files.items())], published_at)


def inspect_inventory(run, entries, published_at=None):
    """Shared full validation for converted files and arbitrary read-only local paths."""
    checks, counts = [], {}
    for role, path in entries:
        before = file_metadata(path)
        reads = fastq_reads(path)
        digest = sha256(path)
        after = file_metadata(path)
        if before != after:
            raise InvalidFastq(f"{path}: changed during FASTQ validation")
        counts[role] = reads
        checks.append({"role": role, "original_role": role,
                       "path": str(((published_at / path.name) if published_at else path).absolute()),
                       "reads": reads, "sha256": digest, **after})
    if set(counts) == {"SE"}:
        return "SE", checks
    if "R1" in counts and "R2" in counts:
        if counts["R1"] != counts["R2"]:
            return "PAIR_MISMATCH", checks
        return ("PE_WITH_ORPHAN" if "ORPHAN" in counts else "PE"), checks
    if "R1" in counts:
        return "R1_ONLY", checks
    if "R2" in counts:
        return "R2_ONLY", checks
    return "INCOMPLETE", checks


def select_layout(details, policy="review"):
    actual = details["actual_layout"]
    details["pairing_reason"] = ""
    if actual in {"R1_ONLY", "PAIR_MISMATCH"} and policy == "r1_as_se":
        details.update(effective_layout="SE", selected_roles=["R1"],
                       ignored_roles=[file["role"] for file in details["files"] if file["role"] != "R1"],
                       pairing_reason=actual.lower())
        return "PASS", "r1_as_se", f"Valid R1 selected as SE under pair_policy=r1_as_se ({actual})"
    if actual == "SE":
        if details["reported_layout"] == "PAIRED":
            return "REVIEW", "paired_archive_without_mates", "Archive reports PAIRED but only an unnumbered SE FASTQ is present"
        details.update(effective_layout="SE", selected_roles=["SE"])
    elif actual in {"PE", "PE_WITH_ORPHAN"}:
        details.update(effective_layout="PE", selected_roles=["R1", "R2"],
                       ignored_roles=["ORPHAN"] if actual == "PE_WITH_ORPHAN" else [])
    else:
        details["pairing_reason"] = actual.lower()
        return "REVIEW", actual.lower(), "No complete equal-count PE pair or eligible SE input"
    return "PASS", ("valid_fastq_orphan_excluded" if actual == "PE_WITH_ORPHAN" else "valid_fastq"), ""


def cache_observation(cache_root, run, validation_path):
    """Trigger revalidation only when an internal cache previously accepted has changed."""
    cached = Path(cache_root) / "fastq" / run
    validation = Path(validation_path)
    try:
        previous = read_json(validation) if validation.is_file() else {}
        if not cached.is_dir():
            return "cache_missing" if previous.get("source") in {"converted", "cache"} else ""
        marker = read_json(cached / "validated.json")
        expected = {Path(file["path"]).name: file for file in marker["files"]}
        actual = {file.name: file_metadata(file) for file in cached.glob("*.fastq.gz")}
        changes = {
            name: metadata for name, metadata in actual.items()
            if name not in expected or any(expected[name].get(key) != value for key, value in metadata.items())
        }
        removed = sorted(set(expected) - set(actual))
        changed_marker = bool(previous.get("files") and previous["files"] != marker["files"])
        if changes or removed or changed_marker:
            return repr((changes, removed, changed_marker))
    except (AttributeError, KeyError, TypeError, OSError, ValueError) as exc:
        return str(exc)
    return ""


def verify_marker(marker, run, project, actual_layout, files):
    """Check an original downloader marker against freshly inspected FASTQs."""
    if not isinstance(marker, dict) or marker.get("run") != run or marker.get("project") != project:
        raise InvalidFastq("Legacy marker has a different Run or BioProject")
    legacy_layout = {"PE_WITH_ORPHAN": "PE", "R2_ONLY": "INCOMPLETE"}.get(
        actual_layout, actual_layout
    )
    if marker.get("layout") not in {legacy_layout, actual_layout}:
        raise InvalidFastq("Legacy marker layout differs from the observed FASTQ layout")
    allowed_status = {"PASS"} if actual_layout in {"SE", "PE", "PE_WITH_ORPHAN"} else {
        "REVIEW_LAYOUT", "REVIEW"
    }
    if marker.get("status") not in allowed_status:
        raise InvalidFastq("Legacy marker does not contain the expected validation status")
    originals = marker.get("files")
    if not isinstance(originals, list) or any(not isinstance(item, dict) for item in originals):
        raise InvalidFastq("Legacy marker has no file inventory")
    if any(not isinstance(item.get("name"), str) for item in originals):
        raise InvalidFastq("Legacy marker has a malformed FASTQ filename")
    known = {item["name"]: item for item in originals}
    if len(known) != len(originals) or set(known) != {Path(item["path"]).name for item in files}:
        raise InvalidFastq("Legacy marker FASTQ inventory differs from the files on disk")
    for file in files:
        name = Path(file["path"]).name
        prior = known[name]
        if any(prior.get(key) != file[key] for key in ("role", "reads", "bytes", "mtime_ns")):
            raise InvalidFastq(f"{name}: role, read count, size or mtime differs from legacy marker")
        if "sha256" in prior and prior["sha256"] != file["sha256"]:
            raise InvalidFastq(f"{name}: checksum differs from legacy marker")
    counts = {file["role"]: file["reads"] for file in files}
    expected_totals = {
        "R1_reads": counts.get("R1", 0),
        "R2_reads": counts.get("R2", 0),
        "SE_reads": counts.get("SE", counts.get("ORPHAN", 0)),
        "orphan_present": int("ORPHAN" in counts),
    }
    if any(key in marker and marker[key] != value for key, value in expected_totals.items()):
        raise InvalidFastq("Legacy marker aggregate read counts differ from the files on disk")


@contextmanager
def run_lock(root, run):
    lock_path = root / ".locks" / f"{run}.lock"
    lock_path.parent.mkdir(parents=True, exist_ok=True)
    with lock_path.open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        yield


def append_log(path, message):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("a", encoding="utf-8") as log:
        log.write(message + "\n")


def tool_version(tool, log):
    result = command([tool, "--version"], log, capture=True)
    output = result.stdout
    if isinstance(output, bytes):
        output = output.decode(errors="replace")
    return output.strip()


def check_disk(root, minimum):
    free = shutil.disk_usage(root).free / 1024**3
    return f"{free:.2f} GiB available, {minimum:g} GiB required" if free < minimum else ""


def find_sra(directory, run):
    return [
        path for extension in ("sra", "sralite")
        for path in directory.rglob(f"{run}.{extension}")
        if path.is_file()
    ]


def retrieve(run, root, legacy, allow_legacy_missing, minimum, max_size, log):
    stage = "download"
    cache = root / "fastq" / run
    pending = root / ".converted" / run
    legacy_fastq = legacy / "fastq_raw" / run if legacy is not None else None
    for directory, source in ((cache, "cache"), (legacy_fastq, "legacy"), (pending, "converted")):
        if directory is not None and directory.exists():
            append_log(log, f"Found {source} FASTQ candidate at {directory}")
            return record(stage, "PASS", "fastq_candidate_available", log, source=source)

    if legacy is not None:
        old_state = legacy / "status" / "download" / f"{run}.json"
        if old_state.is_file():
            try:
                status = read_json(old_state)
                if not isinstance(status, dict):
                    raise ValueError("Expected a JSON object")
            except (ValueError, OSError) as exc:
                return record(
                    stage, "ERROR", "legacy_status_unreadable", log,
                    error_detail=f"{old_state}: {exc}",
                )
            if status.get("status") == "PASS":
                return record(stage, "REVIEW", "legacy_fastq_missing", log, error_detail=str(old_state))
        if not allow_legacy_missing or os.path.lexists(legacy / ".download.lock"):
            return record(
                stage, "PENDING", "legacy_download_protected", log,
                error_detail=f"Missing FASTQ in {legacy}; legacy writers must be quiescent",
            )
    low_space = check_disk(root, minimum)
    if low_space:
        return record(stage, "PENDING", "insufficient_disk_space", log, error_detail=low_space)

    sra_dir = root / "sra" / run
    sra_dir.parent.mkdir(parents=True, exist_ok=True)
    marker = sra_dir / ".workflow-owner.json"
    if sra_dir.exists() and (sra_dir.is_symlink() or not marker.is_file() or
                             read_json(marker) != {"run_accession": run, "owner": str(root.resolve())}):
        return record(stage, "ERROR", "unowned_sra_directory", log, error_detail=str(sra_dir))
    sra_dir.mkdir(parents=True, exist_ok=True)
    write_json(marker, {"run_accession": run, "owner": str(root.resolve())})
    versions = {tool: tool_version(tool, log) for tool in ("prefetch", "vdb-validate")}
    try:
        command(["prefetch", "--max-size", max_size, "-O", sra_dir, run], log)
        files = find_sra(sra_dir, run)
        if len(files) != 1:
            return record(
                stage, "ERROR", "missing_or_ambiguous_sra", log,
                error_detail=f"Expected one archive under {sra_dir}, found {files}",
            )
        command(["vdb-validate", files[0]], log)
    except subprocess.CalledProcessError as exc:
        return record(stage, "ERROR", "sra_command_failed", log, error_detail=str(exc), versions=versions)
    return record(stage, "PASS", "sra_validated", log, source="sra", sra_path=str(files[0]), versions=versions)


def convert(run, root, retrieval, minimum, threads, log):
    stage = "conversion"
    if retrieval["status"] != "PASS":
        return record(stage, "NOT_RUN", "retrieval_not_passed", log)
    if retrieval["source"] != "sra":
        return record(stage, "NOT_RUN", "existing_fastq_candidate", log, source=retrieval["source"])

    cache = root / "fastq" / run
    pending = root / ".converted" / run
    if cache.exists() or pending.exists():
        source = "cache" if cache.exists() else "converted"
        return record(stage, "NOT_RUN", "existing_fastq_candidate", log, source=source)
    low_space = check_disk(root, minimum)
    if low_space:
        return record(stage, "PENDING", "insufficient_disk_space", log, error_detail=low_space)

    archive = Path(retrieval["sra_path"])
    if not archive.is_file():
        return record(stage, "ERROR", "validated_sra_missing", log, error_detail=str(archive))
    versions = {tool: tool_version(tool, log) for tool in ("fasterq-dump", "gzip")}
    scratch = root / ".staging"
    scratch.mkdir(exist_ok=True)
    pending.parent.mkdir(exist_ok=True)
    try:
        with tempfile.TemporaryDirectory(prefix=f"{run}.", dir=scratch) as attempt:
            out_dir = Path(attempt) / "output"
            temp_dir = Path(attempt) / "temp"
            out_dir.mkdir()
            temp_dir.mkdir()
            command([
                "fasterq-dump", archive, "-O", out_dir, "-t", temp_dir,
                "-e", str(threads), "--split-3",
            ], log)
            files = sorted(out_dir.glob("*.fastq"))
            if not files:
                return record(stage, "ERROR", "fasterq_produced_no_fastq", log, versions=versions)
            for file in files:
                command(["gzip", file], log)
            out_dir.rename(pending)
    except subprocess.CalledProcessError as exc:
        return record(stage, "ERROR", "conversion_command_failed", log, error_detail=str(exc), versions=versions)
    return record(stage, "PASS", "fastq_converted", log, source="converted", versions=versions)


def prior_failure(log, previous, **details):
    return record(
        "fastq_validation", previous["status"], previous["reason"], log,
        error_detail=previous.get("error_detail", ""), causes=[previous], **details,
    )


def validation_details(reported_layout):
    return {
        "reported_layout": reported_layout,
        "actual_layout": "",
        "effective_layout": "",
        "files": [],
        "selected_roles": [],
        "ignored_roles": [],
    }


def validate(run, project, root, legacy, reported_layout, retrieval, conversion, log, pair_policy="review"):
    stage = "fastq_validation"
    details = validation_details(reported_layout)
    if retrieval["status"] != "PASS":
        return prior_failure(log, retrieval, **details)
    if conversion["status"] in {"ERROR", "PENDING"}:
        if conversion["reason"] == "fasterq_produced_no_fastq":
            details["actual_layout"] = "INCOMPLETE"
        return prior_failure(log, conversion, **details)

    source = conversion["source"]
    details["source"] = source
    cache = root / "fastq" / run
    if source == "cache":
        candidate = cache
    elif source == "legacy":
        candidate = legacy / "fastq_raw" / run
    else:
        candidate = root / ".converted" / run
        # Resume when publication succeeded immediately before an interruption.
        if not candidate.exists() and cache.is_dir():
            candidate = cache
            source = "cache"
            details["source"] = source
    if source == "legacy" and not (candidate / "validated.json").is_file():
        return record(
            stage, "REVIEW", "legacy_validation_marker_missing", log,
            error_detail=str(candidate), **details,
        )
    if source != "legacy" and not candidate.is_dir():
        return record(
            stage, "REVIEW", "cached_fastq_missing", log,
            error_detail=str(candidate), **details,
        )

    append_log(log, f"Validating {source} FASTQ files at {candidate}")
    try:
        actual, files = inspect_fastqs(run, candidate, published_at=cache if source == "converted" else None)
        if source == "legacy":
            marker = read_json(candidate / "validated.json")
            verify_marker(marker, run, project, actual, files)
            status_path = legacy / "status" / "download" / f"{run}.json"
            if status_path.is_file():
                verify_marker(read_json(status_path), run, project, actual, files)
        elif source == "cache":
            manifest = read_json(candidate / "validated.json")
            if (
                not isinstance(manifest, dict)
                or manifest.get("actual_layout") != actual
                or [{**item, "original_role": item.get("original_role", item["role"])}
                    for item in manifest.get("files", [])] != files
            ):
                raise InvalidFastq(f"{candidate}: files have changed since validation")
    except (ValueError, OSError) as exc:
        append_log(log, str(exc))
        if source == "converted" and isinstance(exc, InvalidFastq) and candidate.is_dir():
            failed = root / ".failed"
            failed.mkdir(exist_ok=True)
            quarantine = Path(tempfile.mkdtemp(prefix=f"{run}.", dir=failed)) / "fastq"
            candidate.rename(quarantine)
            append_log(log, f"Unusable conversion preserved at {quarantine}")
        details["actual_layout"] = "INCOMPLETE"
        return record(stage, "ERROR", "fastq_validation_failed", log, error_detail=str(exc), **details)

    details.update(actual_layout=actual, files=files)
    status, reason, detail = select_layout(details, pair_policy)
    if source == "converted":
        cache.parent.mkdir(exist_ok=True)
        write_json(candidate / "validated.json", {"actual_layout": actual, "files": files})
        candidate.rename(cache)

    if status != "PASS":
        return record(stage, status, reason, log, error_detail=detail, **details)
    sra_dir = root / "sra" / run
    if source != "legacy" and sra_dir.is_dir() and not sra_dir.is_symlink() and (sra_dir / ".workflow-owner.json").is_file() and read_json(sra_dir / ".workflow-owner.json") == {"run_accession": run, "owner": str(root.resolve())}:
        try:
            shutil.rmtree(sra_dir)
        except OSError as exc:
            # The verified FASTQs are safe to analyze if an archive could not be removed.
            append_log(log, f"Could not remove the validated Run's SRA archive: {exc}")
            details["sra_cleanup_error"] = str(exc)
    return record(stage, "PASS", reason, log, error_detail=detail, **details)


def main(snakemake):
    run = snakemake.wildcards.run
    root = Path(snakemake.params.cache_root).absolute()
    legacy = Path(getattr(snakemake.params, "legacy_root", "")).resolve() if getattr(snakemake.params, "legacy_root", "") else None
    if legacy and not legacy.is_dir():
        raise FileNotFoundError(f"Legacy download root is not a directory: {legacy}")
    owner = root.resolve()
    if legacy and (owner.is_relative_to(legacy) or legacy.is_relative_to(owner)):
        raise ValueError(f"New download cache cannot overlap the read-only legacy directory {legacy}")
    owned_paths = (
        root / "sra" / run, root / "fastq" / run, root / ".converted" / run,
        root / ".staging", root / ".failed", root / ".locks" / f"{run}.lock",
    )
    if any(not item.resolve().is_relative_to(owner) for item in owned_paths):
        raise ValueError(f"Run {run} has a managed download path outside {owner}")
    output = Path(snakemake.output[0])
    log = Path(snakemake.log[0])
    step = snakemake.params.step
    with run_lock(root, run):
        append_log(log, f"{step}: {run}")
        if step == "retrieve":
            result = retrieve(
                run, root, legacy, getattr(snakemake.params, "allow_legacy_missing", False),
                snakemake.params.minimum, snakemake.params.max_size, log,
            )
        elif step == "convert":
            result = convert(
                run, root, read_json(snakemake.input.retrieval), snakemake.params.minimum,
                snakemake.threads, log,
            )
        elif step == "validate_local":
            from local_fastq import validate_local
            result = validate_local(run, snakemake.params.project, snakemake.params.reported_layout,
                                    snakemake.params.settings, snakemake.params.output_root,
                                    snakemake.params.allowed_runs, log,
                                    inventory=getattr(snakemake.params, "inventory", None))
        else:
            result = validate(
                run, snakemake.params.project, root, legacy, snakemake.params.reported_layout,
                read_json(snakemake.input.retrieval[0]), read_json(snakemake.input.conversion[0]), log,
                getattr(snakemake.params, "pair_policy", "review"),
            )
        append_log(log, f"{result['status']} {result['reason']} {result.get('error_detail', '')}".rstrip())
        write_json(output, result)


if "snakemake" in globals():
    main(snakemake)
