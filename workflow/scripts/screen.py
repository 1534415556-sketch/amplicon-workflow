"""Run and validate a single FastQC or PIMENTO screening task."""

import math
from pathlib import Path
import re
import subprocess
import tempfile
from zipfile import BadZipFile, ZipFile

from common import command, read_json, record, write_json


STD_THRESHOLD = 0.50
PIMENTO_VERSION = "1.0.3"
# PIMENTO 1.0.3 can tally one more read than its 300,000-read denominator.
STD_MAX_PROPORTION = 300_001 / 300_000
ANSI_CONTROL = re.compile(r"\x1b\[[0-?]*[ -/]*[@-~]")


def one_report(directory, pattern):
    paths = sorted(directory.glob(pattern))
    if len(paths) != 1 or not paths[0].is_file() or paths[0].stat().st_size == 0:
        raise ValueError(f"Expected one nonempty {pattern} report in {directory}")
    return paths[0]


def parse_fastqc(directory):
    """Read the Adapter Content assessment from the complete FastQC archive."""
    html = one_report(directory, "*_fastqc.html")
    archive = one_report(directory, "*_fastqc.zip")
    with ZipFile(archive) as reports:
        summaries = [name for name in reports.namelist() if name.endswith("/summary.txt")]
        data = [
            name for name in reports.namelist() if name.endswith("/fastqc_data.txt")
        ]
        if len(summaries) != 1 or len(data) != 1 or reports.getinfo(data[0]).file_size == 0:
            raise ValueError(f"Incomplete FastQC archive {archive}")
        summary = reports.read(summaries[0]).decode("utf-8")
        header = reports.read(data[0]).splitlines()[0].decode("utf-8")
    assessment = [
        fields[0]
        for line in summary.splitlines()
        if len(fields := line.split("\t")) == 3 and fields[1] == "Adapter Content"
    ]
    if len(assessment) != 1 or assessment[0] not in ("PASS", "WARN", "FAIL"):
        raise ValueError(f"Missing, duplicate, or invalid Adapter Content result in {archive}")
    return {
        "adapter_status": assessment[0],
        "zip_path": str(archive),
        "html_path": str(html),
        "fastqc_version": header.removeprefix("##FastQC").strip()
        if header.startswith("##FastQC") else "",
    }


def proportion(text):
    value = float(text)
    if not math.isfinite(value) or not 0 <= value <= STD_MAX_PROPORTION:
        raise ValueError(f"Invalid standard-primer proportion {text!r}")
    return value


def parse_proportions(raw):
    matches = {}
    for line in raw.splitlines():
        key, separator, value = line.rpartition(":")
        region, delimiter, name = key.partition(";")
        if not separator or not delimiter or not region or not name:
            raise ValueError(f"Malformed standard-primer proportion row {line!r}")
        if (region, name) in matches:
            raise ValueError(f"Duplicate standard-primer entry {key!r}")
        matches[region, name] = proportion(value)
    return matches


def parse_selected(raw, fasta, matches):
    if not raw and not fasta:
        if any(value > STD_THRESHOLD for value in matches.values()):
            raise ValueError("Empty STD result conflicts with reported primer proportions")
        return []

    rows = raw.splitlines()
    fasta_rows = fasta.splitlines()
    if len(rows) not in (2, 3) or not rows[0] or len(fasta_rows) != (len(rows) - 1) * 2:
        raise ValueError("Malformed selected primer text or FASTA report")

    region = rows[0]
    selected = []
    for index, row in enumerate(rows[1:]):
        name, separator, text = row.rpartition(": ")
        if not separator or not name or fasta_rows[2 * index] != f">{name}":
            raise ValueError(f"Selected primer text and FASTA disagree for {row!r}")
        value = proportion(text)
        sequence = fasta_rows[2 * index + 1]
        if not sequence or value <= STD_THRESHOLD or matches.get((region, name)) != value:
            raise ValueError(f"Incomplete or inconsistent selected primer record {row!r}")
        selected.append({"region": region, "name": name, "proportion": value})
    return selected


def parse_std(directory, log_path):
    selected = directory / "result_std_primer_out.txt"
    fasta = directory / "result_std_primers.fasta"
    proportions_path = directory / "all_standard_primer_proportions.txt"
    for report in (selected, fasta, proportions_path):
        if not report.is_file():
            raise ValueError(f"Missing STD report {report}")

    log_text = ANSI_CONTROL.sub("", log_path.read_text(encoding="utf-8", errors="replace"))
    library_counts = re.findall(r"\b([1-9][0-9]*) primers loaded\b", log_text)
    matches = parse_proportions(proportions_path.read_text(encoding="utf-8"))
    if len(library_counts) != 1 or len(matches) != int(library_counts[0]):
        raise ValueError("Standard-primer proportions are incomplete for the loaded library")

    primers = parse_selected(
        selected.read_text(encoding="utf-8"), fasta.read_text(encoding="utf-8"), matches
    )
    best = max(matches, key=matches.get)
    return {
        "std_positive": bool(primers),
        "selected_primers": primers,
        "max_primer": ";".join(best),
        "max_proportion": matches[best],
        "primer_proportions_path": str(proportions_path),
        "primer_report_path": str(selected),
        "primer_fasta_path": str(fasta),
    }


def parse_atp(directory):
    report = directory / "result_general_primer_out.txt"
    if not report.is_file():
        raise ValueError(f"Missing ATP report {report}")
    flags = report.read_text(encoding="utf-8").splitlines()
    if len(flags) != 2 or any(flag not in ("0", "1") for flag in flags):
        raise ValueError(f"Expected two ATP flags in {report}")
    return {"atp_5p": flags[0] == "1", "atp_3p": flags[1] == "1", "atp_path": str(report)}


def run_standard(fastq, reports, log_path, mode, threads):
    args = ["pimento", "std", "-i", str(fastq), "-o", "result", "-m", "0.50", "-t", str(threads)]
    if mode in ("merged", "rc_merged"):
        args.append("--merged")
    if mode == "rc_merged":
        with tempfile.TemporaryDirectory(prefix="rc-", dir=reports) as scratch:
            reverse = Path(scratch) / "reverse_complement.fastq.gz"
            command(
                ["seqkit", "seq", "-r", "-p", "-j", str(min(threads, 2)), "-o",
                 str(reverse), str(fastq)],
                log_path, cwd=reports,
            )
            args[3] = str(reverse)
            command(args, log_path, cwd=reports)
    else:
        command(args, log_path, cwd=reports)
    return parse_std(reports, log_path)


def check_pimento_version(output, log_path):
    # The CLI import writes a fixed report name even for --version.
    with tempfile.TemporaryDirectory(prefix="version-", dir=log_path.parent) as scratch:
        result = command(["pimento", "--version"], log_path, cwd=scratch, capture=True)
    version_line = ANSI_CONTROL.sub("", result.stdout).strip()
    if not re.search(rf"\bpimento, version {re.escape(PIMENTO_VERSION)}$", version_line):
        raise RuntimeError(f"Expected PIMENTO {PIMENTO_VERSION}, received {version_line!r}. See {log_path}")
    write_json(output, {"pimento_version": PIMENTO_VERSION})


def command_error(exc, log_path):
    with log_path.open("rb") as log:
        log.seek(max(0, log_path.stat().st_size - 4096))
        tail = ANSI_CONTROL.sub("", log.read().decode("utf-8", errors="replace"))
    lines = [line.strip() for line in tail.splitlines() if line.strip()]
    return "\n".join([str(exc), *lines[-5:]])


def main(smk):
    stage = smk.params.stage
    log_path = Path(smk.log[0]).absolute()
    log_path.parent.mkdir(parents=True, exist_ok=True)
    log_path.write_text("", encoding="utf-8")
    if stage == "pimento_version":
        check_pimento_version(smk.output.status, log_path)
        return

    role = smk.wildcards.role
    mode = getattr(smk.wildcards, "mode", "atp" if stage == "pimento_atp" else "")
    reports = Path(smk.output.reports).absolute()
    reports.mkdir(parents=True, exist_ok=True)
    validation = read_json(smk.input.validation)
    matching = [item for item in validation["files"] if item["role"] == role]
    if len(matching) > 1:
        raise RuntimeError(f"Validation contains duplicate FASTQ roles: {role}")
    file = matching[0] if matching else None
    reason = ""
    if validation["status"] != "PASS":
        reason = "validation_not_passed"
    elif file is None:
        reason = "role_not_present"
    elif stage != "fastqc" and read_json(smk.input.fastqc)["status"] != "PASS":
        reason = "fastqc_not_passed"
    elif stage == "pimento_std":
        single = validation["effective_layout"] == "SE" and role in validation["selected_roles"]
        required = {"merged", "rc_merged"} if single else {"unmerged"}
        if mode not in required:
            reason = "mode_not_applicable"
    if reason:
        log_path.write_text(f"NOT_RUN {reason}\n", encoding="utf-8")
        write_json(smk.output.status, record(
            stage, "NOT_RUN", reason, log_path, role=role, mode=mode,
            report_directory=str(reports),
        ))
        return
    fastq = Path(file["path"]).absolute()
    from download import file_metadata
    observed = file_metadata(fastq)
    expected = {key: file.get(key) for key in observed}
    if observed != expected:
        raise RuntimeError(f"FASTQ changed since validation: {fastq}; rerun its validation")

    details = {}
    error = ""
    try:
        if stage == "fastqc":
            command(
                ["fastqc", "--threads", str(smk.threads), "--outdir",
                 str(reports), str(fastq)],
                log_path, cwd=reports,
            )
            details = parse_fastqc(reports)
            adapter = details["adapter_status"]
            status = "PASS" if adapter == "PASS" else "REVIEW"
            reason = f"adapter_{adapter.lower()}"
        elif stage == "pimento_std":
            details = run_standard(fastq, reports, log_path, mode, smk.threads)
            status, reason = ("REVIEW", "std_positive") if details["std_positive"] else (
                "PASS", "std_negative")
        elif stage == "pimento_atp":
            command(
                ["pimento", "are_there_primers", "-i", str(fastq), "-o", "result"],
                log_path, cwd=reports,
            )
            details = parse_atp(reports)
            status, reason = (
                ("REVIEW", "atp_positive") if details["atp_5p"] or details["atp_3p"]
                else ("PASS", "atp_negative")
            )
        else:
            raise RuntimeError(f"Unknown screen task {stage!r}")
    except subprocess.CalledProcessError as exc:
        if exc.returncode < 0 or exc.returncode in (126, 127, 130, 137, 143):
            raise
        status, reason = "ERROR", "command_failed"
        error = command_error(exc, log_path)
        details["exit_code"] = exc.returncode
    except (ValueError, BadZipFile) as exc:
        status, reason = "ERROR", "incomplete_or_invalid_report"
        error = str(exc)

    if file_metadata(fastq) != expected:
        raise RuntimeError(f"FASTQ changed during screening: {fastq}; rerun its validation")
    if stage.startswith("pimento_"):
        details.update(read_json(smk.input.version))
    write_json(
        smk.output.status,
        record(stage, status, reason, log_path, error_detail=error, role=role, mode=mode,
               report_directory=str(reports), **details),
    )


if "snakemake" in globals():
    main(snakemake)
