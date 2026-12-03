#!/usr/bin/env python3
"""Resolve an accession list to cached ENA metadata for either workflow input mode."""

import argparse
import csv
import io
import math
import os
import re
import tempfile
import time
from pathlib import Path
from urllib.error import HTTPError, URLError
from urllib.parse import urlencode
from urllib.request import urlopen

from common import write_json

ENA_URL = "https://www.ebi.ac.uk/ena/portal/api/filereport"
FIELDS = ("run_accession", "study_accession", "library_layout")
COLUMNS = ("run_accession", "bioproject", "library_layout")
RUN = re.compile(r"[SED]RR[0-9]+")
PROJECT = re.compile(r"PRJ(?:NA|EB|DB)[0-9]+")
FAILURES = (
    "run_accession", "bioproject", "analysis_group", "stage", "role",
    "status", "reason", "error_detail", "log_path", "mode", "diagnostic_only",
)


class StudyAccessionError(ValueError):
    """An archive Study identifier cannot safely substitute for a BioProject."""


def read_accessions(path):
    lines = [line.strip() for line in Path(path).read_text(encoding="utf-8-sig").splitlines()
             if line.strip() and not line.lstrip().startswith("#")]
    if lines and lines[0] == "run_accession":
        lines.pop(0)
    if any("\t" in line or "\x00" in line for line in lines):
        raise ValueError("Accession input must contain one Run per line; supply a metadata TSV as cache")
    if not lines:
        raise ValueError("Accession input contains no entries")
    return list(dict.fromkeys(lines))


def checked_rows(text, columns, label):
    reader = csv.DictReader(io.StringIO(text), delimiter="\t")
    headers = reader.fieldnames or []
    if not set(columns).issubset(headers) or len(headers) != len(set(headers)):
        raise ValueError(f"{label}: missing required fields or duplicate column names")
    rows = list(reader)
    for line, row in enumerate(rows, start=2):
        if None in row or None in row.values():
            raise ValueError(f"{label}:{line}: incorrect number of TAB-delimited fields")
    return rows


def validate_sample(row, expected=None):
    run = row.get("run_accession", "").strip()
    project = row.get("bioproject", "").strip()
    layout = row.get("library_layout", "").strip().upper()
    if not RUN.fullmatch(run) or (expected is not None and run != expected):
        raise ValueError(f"Metadata does not identify the requested Run: {run!r}")
    if not PROJECT.fullmatch(project):
        raise StudyAccessionError(
            f"Expected a PRJNA, PRJEB or PRJDB BioProject accession, received {project!r}; "
            "SRP, ERP and DRP Study accessions require a verified BioProject mapping"
        )
    if layout not in {"PAIRED", "SINGLE", ""}:
        raise ValueError(f"Unrecognized library layout: {layout!r}")
    return dict(zip(COLUMNS, (run, project, layout)))


def parse_report(run, report):
    rows = checked_rows(report, FIELDS, "ENA report")
    if len(rows) != 1:
        raise ValueError("ENA report does not uniquely identify the requested Run")
    return validate_sample({
        "run_accession": rows[0]["run_accession"],
        "bioproject": rows[0]["study_accession"],
        "library_layout": rows[0]["library_layout"],
    }, run)


def log_message(path, message):
    if path:
        with Path(path).open("a", encoding="utf-8") as handle:
            handle.write(message + "\n")


def validate_settings(timeout, retries):
    if isinstance(timeout, bool) or not isinstance(timeout, (int, float)) or not math.isfinite(timeout) or timeout <= 0:
        raise ValueError("metadata.timeout must be a finite positive number of seconds")
    if isinstance(retries, bool) or not isinstance(retries, int) or not 1 <= retries <= 10:
        raise ValueError("metadata.retries must be an integer from 1 to 10 (total request attempts)")


def lookup_run(run, *, timeout=30, retries=3, log_path=None):
    validate_settings(timeout, retries)
    query = urlencode({
        "accession": run, "result": "read_run", "fields": ",".join(FIELDS), "format": "tsv",
    })
    url = f"{ENA_URL}?{query}"
    for attempt in range(retries):
        time.sleep(0.25)
        log_message(log_path, f"GET {url} attempt={attempt + 1}/{retries} timeout={timeout}")
        try:
            with urlopen(url, timeout=timeout) as response:
                report = response.read().decode("utf-8-sig")
            result = parse_report(run, report)
            log_message(log_path, f"{run}: HTTP request succeeded; BioProject={result['bioproject']}")
            return result
        except HTTPError as exc:
            log_message(log_path, f"{run}: HTTP {exc.code}: {exc.reason}")
            if attempt == retries - 1 or (exc.code != 429 and not 500 <= exc.code < 600):
                raise
        except (URLError, TimeoutError, ConnectionError) as exc:
            log_message(log_path, f"{run}: {type(exc).__name__}: {exc}")
            if attempt == retries - 1:
                raise
        time.sleep(min(2 ** attempt, 30))
    raise RuntimeError("Unreachable retry state")


def failure(run, reason, detail, log_path):
    return dict(
        run_accession=run, bioproject="", analysis_group="", stage="metadata", role="",
        status="ERROR", reason=reason, error_detail=" ".join(str(detail).split()),
        log_path=str(log_path or ""), mode="", diagnostic_only=False,
    )


def prepare_metadata(accessions, lookup, *, cached=None, log_path=None, on_success=None):
    rows, failures = [], []
    cached = cached or {}
    for run in dict.fromkeys(accessions):
        if not RUN.fullmatch(run):
            failures.append(failure(run, "invalid_accession", "Expected an SRR, ERR or DRR accession", log_path))
            continue
        try:
            sample = validate_sample(cached[run] if run in cached else lookup(run), run)
        except (OSError, ValueError, URLError) as exc:
            reason = "metadata_study_not_bioproject" if isinstance(exc, StudyAccessionError) else "metadata_lookup_failed"
            failures.append(failure(run, reason, exc, log_path))
            log_message(log_path, f"{run}: ERROR {reason}: {exc}")
            continue
        rows.append(sample)
        if on_success is not None and run not in cached:
            on_success(sample)
    return rows, failures


def read_cache(path):
    rows = checked_rows(Path(path).read_text(encoding="utf-8-sig"), COLUMNS, str(path))
    cached = {}
    for row in rows:
        sample = validate_sample(row)
        run = sample["run_accession"]
        if run in cached:
            raise ValueError(f"Metadata cache {path} has duplicate Run {run}")
        cached[run] = sample
    return cached


def write_tsv(path, columns, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(mode="w", newline="", encoding="utf-8",
                                     dir=path.parent, prefix=f".{path.name}.", delete=False) as handle:
        temporary = Path(handle.name)
        try:
            writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
            handle.flush()
            os.fsync(handle.fileno())
            temporary.replace(path)
        finally:
            temporary.unlink(missing_ok=True)


def protect_paths(read_paths, write_paths):
    paths = [Path(path) for path in [*read_paths, *write_paths]]
    for index, path in enumerate(paths):
        for other in paths[:index]:
            if path.resolve() == other.resolve() or (path.exists() and other.exists() and path.samefile(other)):
                raise ValueError(f"Metadata input, cache, output and log paths must be distinct: {path} and {other}")
    for path in map(Path, write_paths):
        if path.is_symlink() or (path.exists() and not path.is_file()):
            raise ValueError(f"Metadata output must be a regular workflow-owned file: {path}")


def run_metadata(input_path, output_path, failures_path, *, cache="", timeout=30, retries=3,
                 status_path=None, log_path=None, lookup=None):
    """Resolve metadata; only malformed configuration/input/cache errors abort the job."""
    validate_settings(timeout, retries)
    input_path, output_path, failures_path = map(Path, (input_path, output_path, failures_path))
    # Undeclared sidecar survives Snakemake's removal of incomplete declared outputs.
    resume_path = output_path.with_name(f".{output_path.name}.successful.tsv")
    reads = [input_path, *([Path(cache)] if cache else [])]
    writes = [output_path, failures_path, resume_path]
    writes.extend(Path(path) for path in (status_path, log_path) if path)
    protect_paths(reads, writes)
    accessions = read_accessions(input_path)
    cached = {}
    for path in [*([Path(cache)] if cache else []), output_path, resume_path]:
        if path in (output_path, resume_path) and not path.exists():
            continue
        for run, sample in read_cache(path).items():
            if run in cached and cached[run] != sample:
                raise ValueError(f"Conflicting metadata for {run} in cache {path}")
            cached[run] = sample
    if log_path:
        Path(log_path).parent.mkdir(parents=True, exist_ok=True)
    wanted = set(accessions)
    selected = {run: cached[run] for run in accessions if run in cached}
    log_message(log_path, f"Unique entries={len(accessions)}; cached={len(selected)}; ENA={ENA_URL}")

    def persist(sample):
        cached[sample["run_accession"]] = sample
        selected[sample["run_accession"]] = sample
        write_tsv(resume_path, COLUMNS, cached.values())
        write_tsv(output_path, COLUMNS, (selected[run] for run in accessions if run in selected))

    # Preserve reusable evidence before any network calls, including interrupted retries.
    write_tsv(resume_path, COLUMNS, cached.values())
    lookup = lookup or (lambda run: lookup_run(run, timeout=timeout, retries=retries, log_path=log_path))
    rows, failures = prepare_metadata(accessions, lookup, cached=selected, log_path=log_path, on_success=persist)
    assert all(row["run_accession"] in wanted for row in rows)
    write_tsv(output_path, COLUMNS, rows)
    write_tsv(failures_path, FAILURES, failures)
    payload = {"samples": rows, "failures": failures, "accessions": accessions}
    if status_path:
        write_json(status_path, payload)
    log_message(log_path, f"Resolved={len(rows)}; failed={len(failures)}")
    return payload


def workflow_main(job):
    settings = dict(job.params.settings)
    unknown = set(settings) - {"cache", "timeout", "retries"}
    if unknown:
        raise ValueError(f"Unknown metadata settings: {sorted(unknown)}")
    return run_metadata(
        job.input.accessions, job.output.runs, job.output.failures,
        status_path=job.output.status, log_path=job.log[0], **settings,
    )


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True, help="One Run accession per line")
    parser.add_argument("--output", type=Path, required=True, help="Output runs TSV")
    parser.add_argument("--failures", type=Path, help="Default: metadata_failures.tsv beside output")
    parser.add_argument("--cache", type=Path, help="Read-only runs TSV cache")
    parser.add_argument("--timeout", type=float, default=30, help="Request timeout in seconds (default: 30)")
    parser.add_argument("--retries", type=int, default=3, help="Total request attempts, 1–10 (default: 3)")
    args = parser.parse_args(argv)
    try:
        payload = run_metadata(
            args.input, args.output, args.failures or args.output.with_name("metadata_failures.tsv"),
            cache=args.cache, timeout=args.timeout, retries=args.retries,
            log_path=args.output.with_name("metadata.log"),
        )
    except (OSError, ValueError) as exc:
        parser.error(str(exc))
    print(f"Unique entries: {len(payload['accessions'])}; resolved: {len(payload['samples'])}; failed: {len(payload['failures'])}")
    return 0 if payload["samples"] else 1


if "snakemake" in globals():
    workflow_main(snakemake)
elif __name__ == "__main__":
    raise SystemExit(main())
