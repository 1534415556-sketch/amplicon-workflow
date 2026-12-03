"""Write tabular handoff and failure reports."""

import csv
import json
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
    "effective_layout", "status", "metadata_status", "validation_status", "download_status", "fastqc_status", "pimento_status",
    "selected_roles", "ignored_roles", "pairing_reason", "missing_roles", "orphan_path", "orphan_reads", "source", "reason", "log_path",
]
HANDOFF = [
    "run_accession", "bioproject", "analysis_group", "effective_layout",
    "actual_layout", "reported_layout", "role", "original_role", "analysis_role", "pairing_reason", "path", "reads", "sha256",
]
PROJECT = [
    "bioproject", "analysis_group", "layout", "effective_analysis_layout", "signature",
    "status", "member_count", "sample_loss_count", "reason", "result_dir", "log_path",
]
AUTO = [
    "run_accession", "bioproject", "analysis_group", "role", "effective_layout",
    "original_status", "file_qc_status", "auto_status", "triggered", "reason", "error_detail",
    "candidates_json", "base_conservation_json", "trigger_evidence_json", "read_match_proportion",
    "proportion_type", "window_starts", "report_directory", "status_path", "log_path",
    "bcv_path", "cutoffs_path", "chosen_cutoffs_path", "primer_fasta_path",
]


def auto_rows(runs, results):
    by_run = {run["run_accession"]: run for run in runs}
    return [{**item, **identify(by_run[item["run_accession"]]),
             "original_status": by_run[item["run_accession"]]["status"],
             "auto_status": item["status"],
             "effective_layout": by_run[item["run_accession"]]["effective_layout"],
             "candidates_json": json.dumps(item.get("candidates", []), sort_keys=True),
             "base_conservation_json": json.dumps(item.get("base_conservation", {}), sort_keys=True),
             "trigger_evidence_json": json.dumps(item.get("trigger_evidence", []), sort_keys=True)}
            for item in sorted(results, key=lambda item: (item["run_accession"], item["role"]))]


def auto_failures(runs, results):
    return [{**item, "stage": "pimento_auto", "status": item["auto_status"], "diagnostic_only": True}
            for item in auto_rows(runs, results) if item["auto_status"] == "ERROR"]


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
    for status in ("ERROR", "PENDING", "REVIEW", "NOT_RUN"):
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
        "metadata_status": "ERROR" if any(item["stage"] == "metadata" for item in run["failures"]) else "PASS",
        "download_status": "NOT_RUN" if run.get("source") == "local" else run["validation_status"],
        "fastqc_status": stage_status(screens, lambda stage: stage == "fastqc", len(selected)),
        "pimento_status": stage_status(screens, lambda stage: stage.startswith("pimento"),
                                       sum(3 if run["effective_layout"] == "SE" else 2 for role in selected)),
        "selected_roles": ",".join(selected),
        "missing_roles": ",".join(item["role"] for item in run.get("missing_files", [])),
        "ignored_roles": ",".join(file["role"] for file in extra),
        "orphan_path": orphan.get("path", ""),
        "orphan_reads": orphan.get("reads", ""),
    }


def handoff_row(run, file):
    return {**run, **identify(run), **file, "original_role": file.get("original_role", file["role"]),
            "analysis_role": "SE" if run["effective_layout"] == "SE" and file["role"] in run["selected_roles"] else file["role"]}


def summarize_qc(runs, directory, auto=()):
    failures = failures_for(runs) + auto_failures(runs, auto)
    rows = [run_row(run) for run in runs]
    details = auto_rows(runs, auto)
    by_run = {}
    for item in details:
        if item["triggered"]:
            by_run.setdefault(item["run_accession"], []).append({key: item.get(key) for key in AUTO})
    for row in rows:
        row["auto_details"] = json.dumps(by_run.get(row["run_accession"], []), sort_keys=True)
    reports = {
        "run_status": (RUN, rows),
        "download_failures": (FAILURE, [item for item in failures if item["stage"] in
                                       {"download", "conversion", "fastq_validation"}]),
        "fastqc_failures": (FAILURE, [item for item in failures if item["stage"] == "fastqc"]),
        "pimento_failures": (FAILURE, [item for item in failures if item["stage"].startswith("pimento")]),
        "manual_review_runs": (RUN + ["auto_details"], [row for row in rows if row["status"] == "REVIEW"]),
        "pimento_auto_results": (AUTO, details),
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


def summarize_analysis(runs, projects, directory, auto=()):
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
        "failures": (FAILURE, failures_for(runs) + auto_failures(runs, auto) + project_failures + losses),
    })


def write_reports(directory, reports):
    for name, (columns, rows) in reports.items():
        write_tsv(directory / f"{name}.tsv", columns, rows)


if "snakemake" in globals():
    runs = list(map(read_json, snakemake.input.runs))
    metadata = read_json(snakemake.input.metadata)
    for failure in metadata["failures"]:
        runs.append({**failure, "bioproject": "", "reported_layout": "", "actual_layout": "",
                     "effective_layout": "", "selected_roles": [], "files": [], "file_decisions": [],
                     "failures": [failure], "validation_status": "NOT_RUN", "source": ""})
    runs.sort(key=lambda item: item["run_accession"])
    directory = Path(snakemake.output[0]).parent
    auto = list(map(read_json, snakemake.input.auto))
    if snakemake.rule == "summarize_qc":
        summarize_qc(runs, directory, auto)
    else:
        summarize_analysis(runs, list(map(read_json, snakemake.input.projects)), directory, auto)
    log = Path(snakemake.log[0])
    log.parent.mkdir(parents=True, exist_ok=True)
    log.write_text(f"Summarized {len(runs)} Runs\n", encoding="utf-8")
