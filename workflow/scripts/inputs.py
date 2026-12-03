"""Metadata validation and input selection for the Snakemake DAG."""

import csv
import os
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


def validate_paths(config):
    """Protect actual read-only inputs and managed output paths, including symlinks."""
    settings = config["input"]
    output = Path(config["output_dir"]).resolve()
    protected = [settings["accessions"], config["metadata"]["cache"], settings["fastq_map"],
                 config["samba"]["source"], config["samba"]["reference"]]
    if settings["mode"] == "fastq":
        if bool(settings["fastq_dir"]) == bool(settings["fastq_map"]):
            raise WorkflowError("FASTQ mode requires exactly one fastq_dir or fastq_map")
        if settings["fastq_dir"] and not Path(settings["fastq_dir"]).is_dir():
            raise WorkflowError("fastq_dir does not exist or is not a directory")
        if settings["fastq_map"]:
            from local_fastq import read_map
            read_map(settings["fastq_map"])  # Structural errors are configuration errors.
    elif settings["fastq_dir"] or settings["fastq_map"]:
        raise WorkflowError("SRA mode cannot specify local FASTQ inputs")
    for value in filter(None, protected):
        if Path(value).resolve().is_relative_to(output):
            raise WorkflowError(f"Read-only input overlaps writable output directory: {value}")
    for name in ("download", "work", "fastqc", "pimento", "analysis", "reports", "logs"):
        if not (output / name).resolve().is_relative_to(output):
            raise WorkflowError(f"Managed output path escapes output_dir through a symlink: {name}")
        # Analysis raw FASTQ links are files, never directory links. Reject nested
        # directory redirects before Snakemake can prepare or remove rule outputs.
        for parent, directories, files in os.walk(output / name, followlinks=False):
            for directory in directories:
                candidate = Path(parent) / directory
                if candidate.is_symlink():
                    raise WorkflowError(f"Managed directory may not be a symlink: {candidate}")
            for filename in files:
                candidate = Path(parent) / filename
                relative = candidate.relative_to(output)
                readonly_analysis_link = name == "analysis" and (
                    ("00.rawdata" in relative.parts and filename.endswith(".fastq.gz")) or
                    (filename == "reference.fa.gz" and candidate.parent.name.startswith("attempt-"))
                )
                if candidate.is_symlink() and not readonly_analysis_link:
                    raise WorkflowError(f"Writable managed file may not be a symlink: {candidate}")



def project_order(projects):
    """Prefer compact projects while starting a large project every third position."""
    remaining = sorted(projects, key=lambda project: (len(projects[project]), project))
    order = []
    while remaining:
        order.append(remaining.pop(-1 if len(order) % 3 == 2 else 0))
    return order
