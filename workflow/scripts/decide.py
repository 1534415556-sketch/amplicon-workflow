"""Reduce the screening results to one decision per file and per Run."""

from pathlib import Path

from common import read_json, record, write_json


def aggregate(records):
    for status in ("ERROR", "PENDING", "REVIEW", "NOT_RUN"):
        if any(item["status"] == status for item in records):
            return status
    return "PASS"


def decide_file(fastqc, primer, role, log, single_end=None):
    single_end = role == "SE" if single_end is None else single_end
    fastqc = read_json(fastqc)
    screens = [fastqc, *map(read_json, primer)]
    status = aggregate(screens)
    std = [item for item in screens if item["stage"] == "pimento_std"]
    atp = next((item for item in screens if item["stage"] == "pimento_atp"), None)
    if fastqc["status"] == "PASS" and (len(std) != (2 if single_end else 1) or atp is None):
        raise ValueError("PIMENTO rule did not return the required screening results")
    candidate = (
        bool(std)
        and all(item["status"] == "PASS" and not item["std_positive"] for item in std)
        and atp is not None
        and atp["status"] == "REVIEW"
        and (atp["atp_5p"] or atp["atp_3p"])
    )
    return record(
        "file_qc", status, "screening_complete", log, role=role,
        screens=screens, auto_candidate=bool(candidate),
    )


def decide_run(validation, decisions, sample, log):
    validation = read_json(validation)
    files = [read_json(path) for path in decisions]
    selected = validation["selected_roles"]
    selected_decisions = [item for item in files if item["role"] in selected]
    status = validation["status"]
    if status == "PASS":
        if not selected or {item["role"] for item in selected_decisions} != set(selected):
            raise ValueError("Run is missing a file decision for a selected FASTQ")
        status = aggregate(selected_decisions)
    failures = [
        {**screen, "role": item["role"],
         "diagnostic_only": item["role"] not in selected}
        for item in files
        for screen in item["screens"]
        if screen["status"] != "PASS"
    ]
    if validation["status"] != "PASS":
        failures.extend(validation.get("causes") or [validation])
    primary = [item for item in failures if item["status"] == status and not item.get("diagnostic_only")]
    reason = primary[0]["reason"] if primary else validation["reason"]
    return record(
        "run_qc", status, reason, primary[0]["log_path"] if primary else log,
        run_accession=sample["run_accession"], bioproject=sample["bioproject"],
        reported_layout=sample["library_layout"], actual_layout=validation["actual_layout"],
        effective_layout=validation["effective_layout"], selected_roles=selected,
        files=validation["files"], file_decisions=files, failures=failures,
        validation_status=validation["status"], source=validation.get("source", ""),
        ignored_roles=validation.get("ignored_roles", []), pairing_reason=validation.get("pairing_reason", ""),
        missing_files=validation.get("missing_files", []),
    )


if "snakemake" in globals():
    log = Path(snakemake.log[0])
    log.parent.mkdir(parents=True, exist_ok=True)
    if snakemake.rule == "decide_file":
        result = decide_file(snakemake.input.fastqc, snakemake.input.pimento,
                             snakemake.wildcards.role, log, snakemake.params.single_end)
    else:
        result = decide_run(snakemake.input.validation, snakemake.input.files,
                            snakemake.params.sample, log)
    log.write_text(f"{result['status']} {result['reason']}\n", encoding="utf-8")
    write_json(snakemake.output[0], result)
