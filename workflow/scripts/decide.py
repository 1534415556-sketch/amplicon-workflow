"""Reduce the screening results to one decision per file and per Run."""

from pathlib import Path

from common import read_json, record, write_json


def aggregate(records):
    known = {"PASS", "ERROR", "PENDING", "REVIEW", "NOT_RUN"}
    if not records or any(item.get("status") not in known for item in records):
        raise ValueError("QC records must contain a recognized status")
    for status in ("ERROR", "PENDING", "REVIEW", "NOT_RUN"):
        if any(item["status"] == status for item in records):
            return status
    return "PASS"


def decide_file(fastqc, primer, role, log, single_end=None):
    single_end = role == "SE" if single_end is None else single_end
    fastqc = read_json(fastqc)
    primer = list(map(read_json, primer))
    if fastqc.get("stage") != "fastqc" or fastqc.get("role") != role:
        raise ValueError("FastQC record does not match the requested file role")
    aggregate([fastqc, *primer])  # Reject unrecognized statuses before filtering slots.
    if fastqc["status"] == "PASS" and fastqc.get("adapter_status") != "PASS":
        raise ValueError("FastQC PASS conflicts with Adapter Content evidence")
    if fastqc["status"] == "REVIEW" and fastqc.get("adapter_status") not in {"WARN", "FAIL"}:
        raise ValueError("FastQC REVIEW conflicts with Adapter Content evidence")
    identities = set()
    for item in primer:
        if item.get("role") != role or item.get("stage") not in {"pimento_std", "pimento_atp"}:
            raise ValueError("PIMENTO record does not match the requested file role/stage")
        mode = item.get("mode")
        if mode not in ({"atp"} if item["stage"] == "pimento_atp" else {"unmerged", "merged", "rc_merged"}):
            raise ValueError("PIMENTO record has an invalid detection mode")
        identity = (item["stage"], mode)
        if identity in identities:
            raise ValueError("PIMENTO record contains a duplicate detection mode")
        identities.add(identity)
        if item["status"] in {"PASS", "REVIEW"}:
            fields = ["std_positive"] if item["stage"] == "pimento_std" else ["atp_5p", "atp_3p"]
            if any(type(item.get(field)) is not bool for field in fields):
                raise ValueError("PIMENTO terminal record is missing Boolean detection evidence")
            if (item["status"] == "REVIEW") != any(item[field] for field in fields):
                raise ValueError("PIMENTO status conflicts with detection evidence")
    required = {"merged", "rc_merged"} if single_end else {"unmerged"}
    for item in primer:
        if item["stage"] == "pimento_std" and item["mode"] not in required and item["status"] != "NOT_RUN":
            raise ValueError("Non-applicable PIMENTO mode was not recorded as NOT_RUN")
    screens = [fastqc, *[item for item in primer
                        if item["stage"] == "pimento_atp" or item.get("mode") in required]]
    status = aggregate(screens)
    std = [item for item in screens if item["stage"] == "pimento_std"]
    atp = next((item for item in screens if item["stage"] == "pimento_atp"), None)
    if fastqc["status"] == "PASS" and ({item["mode"] for item in std} != required or atp is None):
        raise ValueError("PIMENTO rule did not return the required screening results")
    candidate = (
        fastqc["status"] == "PASS"
        and bool(std)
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
    if isinstance(decisions, (str, Path)):
        raise ValueError("Run QC requires resolved file-decision inputs, never a checkpoint placeholder")
    files = [read_json(path) for path in decisions]
    roles = [item["role"] for item in files]
    if len(set(roles)) != len(roles):
        raise ValueError("Run contains duplicate file decisions for the same role")
    aggregate([validation])
    if files:
        aggregate(files)
    present = {item["role"] for item in validation["files"]}
    for item in files:
        if item["role"] not in present and not (
            item["status"] == "NOT_RUN" and item["reason"] in {"role_not_present", "validation_not_passed"}
        ):
            raise ValueError("Unexpected file decision for a role absent from validation")
    files = [item for item in files if item["role"] in present]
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
        validation = read_json(snakemake.input.validation)
        role = snakemake.wildcards.role
        if validation["status"] != "PASS" or role not in {item["role"] for item in validation["files"]}:
            reason = "validation_not_passed" if validation["status"] != "PASS" else "role_not_present"
            result = record("file_qc", "NOT_RUN", reason, log, role=role, screens=[], auto_candidate=False)
        else:
            single = validation["effective_layout"] == "SE" and role in validation["selected_roles"]
            result = decide_file(snakemake.input.fastqc, snakemake.input.pimento, role, log, single)
    else:
        result = decide_run(snakemake.input.validation, snakemake.input.files,
                            snakemake.params.sample, log)
    log.write_text(f"{result['status']} {result['reason']}\n", encoding="utf-8")
    write_json(snakemake.output[0], result)
