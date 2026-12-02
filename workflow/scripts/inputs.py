"""Metadata validation and input selection for the Snakemake DAG."""

import csv
from pathlib import Path

from jsonschema import Draft202012Validator
from snakemake.exceptions import WorkflowError
from yaml import safe_load


def load_samples(path, schema):
    validator = Draft202012Validator(safe_load(Path(schema).read_text()))
    samples = {}
    projects = {}
    try:
        with Path(path).open(encoding="utf-8-sig", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            headers = reader.fieldnames or []
            if not {"run_accession", "bioproject"}.issubset(headers):
                raise WorkflowError("Samples TSV requires run_accession and bioproject columns")
            if len(set(headers)) != len(headers):
                raise WorkflowError("Samples TSV contains duplicate column names")
            for line, row in enumerate(reader, start=2):
                if None in row or None in row.values():
                    raise WorkflowError(f"{path}:{line}: incorrect number of TAB-delimited fields")
                row.setdefault("library_layout", "")
                for issue in validator.iter_errors(row):
                    field = ".".join(map(str, issue.path))
                    raise WorkflowError(f"{path}:{line}: {field} {issue.message}")
                run = row["run_accession"]
                if run in samples:
                    raise WorkflowError(f"{path}:{line}: duplicate accession {run}")
                samples[run] = row
                projects.setdefault(row["bioproject"], []).append(run)
    except OSError as exc:
        raise WorkflowError(f"Cannot read samples TSV {path}: {exc}") from exc
    if not samples:
        raise WorkflowError(f"Samples TSV has no Run accessions: {path}")
    return samples, {project: sorted(runs) for project, runs in sorted(projects.items())}
