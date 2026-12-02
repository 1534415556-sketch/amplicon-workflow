"""Write tabular handoff and failure reports."""

import csv
import os
import tempfile
from pathlib import Path

from common import read_json


FAILURE = [
    "run_accession", "bioproject", "analysis_group", "stage", "role",
    "status", "reason", "error_detail", "log_path", "mode", "diagnostic_only",
]
RUN = [
    "run_accession", "bioproject", "analysis_group", "reported_layout", "actual_layout",
    "effective_layout", "status", "download_status", "fastqc_status", "pimento_status",
    "selected_roles", "ignored_roles", "orphan_path", "orphan_reads", "source", "reason", "log_path",
]
HANDOFF = [
    "run_accession", "bioproject", "analysis_group", "effective_layout",
    "actual_layout", "reported_layout", "role", "path", "reads", "sha256",
]
PROJECT = [
    "bioproject", "analysis_group", "layout", "effective_analysis_layout", "signature",
    "status", "member_count", "sample_loss_count", "reason", "result_dir", "log_path",
]


def write_tsv(path, columns, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(
        mode="w", newline="", encoding="utf-8", dir=path.parent,
        prefix=f".{path.name}.", delete=False,
    ) as handle:
        temporary = Path(handle.name)
        try:
            writer = csv.DictWriter(handle, columns, delimiter="\t", lineterminator="\n", extrasaction="ignore")
            writer.writeheader()
            writer.writerows(rows)
            handle.flush()
            os.replace(temporary, path)
        finally:
            temporary.unlink(missing_ok=True)


def identify(run):
    layout = run["effective_layout"]
    group = f"{run['bioproject']}__{layout}" if layout else ""
    return {"run_accession": run["run_accession"], "bioproject": run["bioproject"], "analysis_group": group}


def failures_for(runs):
    return [{**identify(run), **item} for run in runs for item in run["failures"]]


def stage_status(screens, predicate, expected):
    statuses = [item["status"] for item in screens if predicate(item["stage"])]
    for status in ("ERROR", "PENDING", "REVIEW"):
        if status in statuses:
            return status
    if expected and len(statuses) == expected:
        return "PASS"
    return "NOT_RUN"


def run_row(run):
    selected = run["selected_roles"]
    extra = [file for file in run["files"] if file["role"] not in selected]
    orphan = next((file for file in extra if file["role"] == "ORPHAN"), {})
    screens = [
        screen for item in run["file_decisions"] if item["role"] in selected
        for screen in item["screens"]
    ]
    return {
        **run, **identify(run),
        "download_status": run["validation_status"],
        "fastqc_status": stage_status(screens, lambda stage: stage == "fastqc", len(selected)),
        "pimento_status": stage_status(screens, lambda stage: stage.startswith("pimento"),
                                       sum(3 if role == "SE" else 2 for role in selected)),
        "selected_roles": ",".join(selected),
        "ignored_roles": ",".join(file["role"] for file in extra),
        "orphan_path": orphan.get("path", ""),
        "orphan_reads": orphan.get("reads", ""),
    }


def handoff_row(run, file):
    return {**run, **identify(run), **file}


def summarize_qc(runs, directory):
    failures = failures_for(runs)
    rows = [run_row(run) for run in runs]
    reports = {
        "run_status": (RUN, rows),
        "download_failures": (FAILURE, [item for item in failures if item["stage"] in
                                       {"download", "conversion", "fastq_validation"}]),
        "fastqc_failures": (FAILURE, [item for item in failures if item["stage"] == "fastqc"]),
        "pimento_failures": (FAILURE, [item for item in failures if item["stage"].startswith("pimento")]),
        "manual_review_runs": (RUN, [row for row in rows if row["status"] == "REVIEW"]),
        "fastq_ready_auto": (HANDOFF, [
            handoff_row(run, file) for run in runs if run["status"] == "PASS"
            for file in run["files"] if file["role"] in run["selected_roles"]
        ]),
        "pimento_auto_candidates": (HANDOFF, [
            handoff_row(run, file) for run in runs
            for item in run["file_decisions"] if item["auto_candidate"]
            for file in run["files"] if file["role"] == item["role"]
        ]),
    }
    write_reports(directory, reports)


def summarize_analysis(runs, projects, directory):
    project_rows = []
    project_failures = []
    losses = []
    accessions = []
    for project in projects:
        if not project["groups"]:
            pending = project["pending_runs"]
            project_rows.append({
                "bioproject": project["bioproject"], "status": "PENDING" if pending else "NOT_RUN",
                "reason": "pending_run_decisions" if pending else "no_passing_run",
                "member_count": 0, "sample_loss_count": 0,
            })
        for analysis in project["analyses"]:
            ident = {key: analysis[key] for key in ("analysis_group", "bioproject", "layout", "signature")}
            plan = project["groups"][analysis["layout"]]
            sample_losses = [{**ident, **item} for item in analysis.get("sample_losses", [])]
            losses.extend(sample_losses)
            project_rows.append({
                **analysis, **ident, "member_count": len(plan["members"]), "sample_loss_count": len(sample_losses),
            })
            if analysis["status"] != "PASS":
                project_failures.append({**ident, **analysis})
            accessions.extend({
                "project": analysis["analysis_group"], "srr": member["run_accession"],
            } for member in plan["members"])
    write_reports(directory, {
        "samba_projects": (PROJECT, project_rows),
        "samba_failures": (FAILURE, project_failures + losses),
        "samba_sample_losses": (FAILURE, losses),
        "samba_accessions": (["project", "srr"], accessions),
        "failures": (FAILURE, failures_for(runs) + project_failures + losses),
    })


def write_reports(directory, reports):
    for name, (columns, rows) in reports.items():
        write_tsv(directory / f"{name}.tsv", columns, rows)


if "snakemake" in globals():
    runs = list(map(read_json, snakemake.input.runs))
    directory = Path(snakemake.output[0]).parent
    if snakemake.rule == "summarize_qc":
        summarize_qc(runs, directory)
    else:
        summarize_analysis(runs, list(map(read_json, snakemake.input.projects)), directory)
    log = Path(snakemake.log[0])
    log.parent.mkdir(parents=True, exist_ok=True)
    log.write_text(f"Summarized {len(runs)} Runs\n", encoding="utf-8")
