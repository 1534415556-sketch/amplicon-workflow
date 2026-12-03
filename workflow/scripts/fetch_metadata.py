#!/usr/bin/env python3
"""Create a workflow samples TSV from a list of public INSDC Run accessions."""

import argparse
import csv
import io
import re
import tempfile
import time
from pathlib import Path
from urllib.error import HTTPError, URLError
from urllib.parse import urlencode
from urllib.request import urlopen

ENA_URL = "https://www.ebi.ac.uk/ena/portal/api/filereport"
FIELDS = ("run_accession", "study_accession", "library_layout")
COLUMNS = ("run_accession", "bioproject", "library_layout")
RUN = re.compile(r"[SED]RR[0-9]+")
PROJECT = re.compile(r"PRJ(?:NA|EB|DB)[0-9]+")
FAILURES = ("run_accession", "reason", "error_detail")


def read_accessions(path):
    lines = [line.strip() for line in Path(path).read_text(encoding="utf-8-sig").splitlines()
             if line.strip() and not line.lstrip().startswith("#")]
    if lines and lines[0] == "run_accession":
        lines.pop(0)
    return list(dict.fromkeys(lines))


def parse_report(run, report):
    reader = csv.DictReader(io.StringIO(report), delimiter="\t")
    if not set(FIELDS).issubset(reader.fieldnames or []):
        raise ValueError("ENA report is missing required fields")
    rows = list(reader)
    if len(rows) != 1 or rows[0].get("run_accession") != run:
        raise ValueError("ENA report does not uniquely identify the requested Run")
    row = rows[0]
    project = (row.get("study_accession") or "").strip()
    layout = (row.get("library_layout") or "").strip().upper()
    if not PROJECT.fullmatch(project):
        raise ValueError(f"Expected a BioProject accession, received {project!r}")
    if layout not in {"PAIRED", "SINGLE", ""}:
        raise ValueError(f"Unrecognized library layout: {layout!r}")
    return dict(zip(COLUMNS, (run, project, layout)))


def lookup_run(run):
    query = urlencode({
        "accession": run,
        "result": "read_run",
        "fields": ",".join(FIELDS),
        "format": "tsv",
    })
    for attempt in range(3):
        # Sequential requests with a conservative pause between requests.
        time.sleep(0.25)
        try:
            with urlopen(f"{ENA_URL}?{query}", timeout=30) as response:
                return parse_report(run, response.read().decode("utf-8-sig"))
        except HTTPError as exc:
            if attempt == 2 or (exc.code != 429 and not 500 <= exc.code < 600):
                raise
        except (URLError, TimeoutError):
            if attempt == 2:
                raise
        time.sleep(2 ** attempt)
    raise RuntimeError("Unreachable retry state")


def prepare_metadata(accessions, lookup):
    rows, failures = [], []
    for run in accessions:
        if not RUN.fullmatch(run):
            failures.append(dict(run_accession=run, reason="invalid_accession",
                                 error_detail="Expected an SRR, ERR or DRR accession"))
            continue
        try:
            rows.append(lookup(run))
        except (OSError, ValueError, URLError) as exc:
            failures.append(dict(run_accession=run, reason="metadata_lookup_failed",
                                 error_detail=" ".join(str(exc).split())))
    return rows, failures


def write_tsv(path, columns, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(mode="w", newline="", encoding="utf-8",
                                     dir=path.parent, delete=False) as handle:
        temporary = Path(handle.name)
        try:
            writer = csv.DictWriter(handle, fieldnames=columns,
                                    delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
            handle.flush()
            temporary.replace(path)
        finally:
            temporary.unlink(missing_ok=True)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True,
                        help="Text file containing one Run accession per line")
    parser.add_argument("--output", type=Path, required=True,
                        help="Output samples TSV")
    parser.add_argument("--failures", type=Path,
                        help="Failure TSV (default: metadata_failures.tsv beside output)")
    args = parser.parse_args(argv)
    failures_path = args.failures or args.output.with_name("metadata_failures.tsv")
    if len({args.input.resolve(), args.output.resolve(), failures_path.resolve()}) != 3:
        parser.error("Input, output and failure paths must be distinct")
    accessions = read_accessions(args.input)
    rows, failures = prepare_metadata(accessions, lookup_run)
    write_tsv(args.output, COLUMNS, rows)
    write_tsv(failures_path, FAILURES, failures)
    print(f"Unique entries: {len(accessions)}; resolved: {len(rows)}; failed: {len(failures)}")
    return 0 if rows else 1


if __name__ == "__main__":
    raise SystemExit(main())
