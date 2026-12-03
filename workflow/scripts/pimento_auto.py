"""Run PIMENTO 1.0.3 AUTO once per positive FASTQ, without changing Run QC."""

import csv
import math
import os
from pathlib import Path
import re
import subprocess

from common import command, read_json, record, write_json
from download import file_metadata
from screen import PIMENTO_VERSION, STD_MAX_PROPORTION, command_error


def positive_evidence(qc):
    # File QC contains only the STD modes required for this effective layout.
    return [item for item in qc["screens"] if item.get("status") == "REVIEW" and (
        item.get("stage") == "pimento_std" and item.get("std_positive") is True
        or item.get("stage") == "pimento_atp" and (
            item.get("atp_5p") is True or item.get("atp_3p") is True))]


def parse_auto(directory):
    """Validate the native BCV, candidate cutoff, chosen cutoff and FASTA outputs."""
    paths = {name: directory / f"result_{suffix}" for name, suffix in {
        "bcv_path": "bcv.tsv", "cutoffs_path": "cutoffs.tsv",
        "chosen_cutoffs_path": "chosen_cutoffs.txt", "primer_fasta_path": "auto_primers.fasta",
    }.items()}
    for path in paths.values():
        if not path.is_file() or not path.stat().st_size:
            raise ValueError(f"Missing or empty AUTO report: {path}")

    with paths["bcv_path"].open(newline="") as handle:
        rows = list(csv.reader(handle, delimiter="\t"))
    starts = list(range(2, 25))  # PIMENTO 1.0.3's native five-base BCV windows.
    if len(rows) != 3 or rows[0] != ["", *map(str, starts)]:
        raise ValueError("Incomplete AUTO BCV header or strand rows")
    conservation = {}
    for row in rows[1:]:
        if len(row) != 24 or row[0] not in {"F", "R"} or row[0] in conservation:
            raise ValueError("Malformed or duplicate AUTO BCV strand")
        values = list(map(float, row[1:]))
        if any(not math.isfinite(value) or not 0 <= value <= STD_MAX_PROPORTION for value in values):
            raise ValueError("Invalid AUTO base-conservation value")
        conservation[row[0]] = values

    with paths["cutoffs_path"].open(newline="") as handle:
        rows = list(csv.reader(handle, delimiter="\t"))
    if not rows or rows[0] != ["strand", "inf_point"] or len(rows) < 2:
        raise ValueError("Missing AUTO candidate cutoff rows")
    cutoffs = {}
    for row in rows[1:]:
        if len(row) != 2 or row[0] not in {"F", "R"}:
            raise ValueError("Malformed AUTO candidate cutoff")
        position = int(row[1])
        if not 10 <= position <= 20 or position in cutoffs.get(row[0], []):
            raise ValueError("Invalid or duplicate AUTO candidate cutoff")
        cutoffs.setdefault(row[0], []).append(position)

    chosen = {}
    for line in paths["chosen_cutoffs_path"].read_text().splitlines():
        match = re.fullmatch(r"([FR]): ([0-9]+)", line)
        if not match or match[1] in chosen:
            raise ValueError("Malformed or duplicate chosen AUTO cutoff")
        strand, cutoff = match[1], int(match[2])
        if cutoff - 5 not in cutoffs.get(strand, []):
            raise ValueError("Chosen AUTO cutoff is absent from candidate cutoffs")
        chosen[strand] = cutoff

    fasta = paths["primer_fasta_path"].read_text().splitlines()
    sequences = {}
    if len(fasta) % 2:
        raise ValueError("Incomplete AUTO primer FASTA")
    for name, sequence in zip(fasta[::2], fasta[1::2]):
        if name not in {">F_auto", ">R_auto"} or name[1] in sequences or not re.fullmatch(r"[ACGTRYSWKMBDHVN]+", sequence):
            raise ValueError("Malformed AUTO primer FASTA")
        sequences[name[1]] = sequence
    if set(chosen) != set(cutoffs) or set(sequences) != set(chosen):
        raise ValueError("AUTO cutoff and FASTA strands disagree")
    return {
        **{name: str(path) for name, path in paths.items()},
        "candidates": [{"strand": strand, "read_end": "5p" if strand == "F" else "3p",
                        "sequence": sequences[strand], "cutoff": chosen[strand],
                        "orientation": "original_read" if strand == "F" else "reverse_complement_end_consensus"}
                       for strand in ("F", "R") if strand in chosen],
        "window_starts": starts, "base_conservation": conservation,
        "proportion_type": "window_mean_base_conservation",
        "read_match_proportion": None,  # AUTO does not report primer-containing read fractions.
    }


def main(smk):
    log = Path(smk.log[0]).absolute()
    log.parent.mkdir(parents=True, exist_ok=True)
    log.write_text("")
    reports = Path(smk.output.reports).absolute()
    reports.mkdir(parents=True, exist_ok=True)
    validation, qc = read_json(smk.input.validation), read_json(smk.input.qc)
    role = smk.wildcards.role
    evidence = positive_evidence(qc)
    details = {"run_accession": smk.wildcards.run, "role": role, "mode": "auto",
               "file_qc_status": qc["status"], "effective_layout": validation["effective_layout"],
               "triggered": bool(evidence), "trigger_evidence": evidence,
               "diagnostic_only": True, "strands": "FR", "candidates": [],
               "report_directory": str(reports), "status_path": str(smk.output.status),
               "read_match_proportion": None}
    files = [item for item in validation["files"] if item["role"] == role]
    fastqc = [item for item in qc["screens"] if item["stage"] == "fastqc"]
    if validation["status"] != "PASS" or not files or not evidence:
        reason = "validation_not_passed" if validation["status"] != "PASS" else (
            "role_not_present" if not files else "no_positive_screen")
        log.write_text(f"NOT_RUN {reason}\n")
        write_json(smk.output.status, record("pimento_auto", "NOT_RUN", reason, log, **details))
        return
    version = read_json(smk.input.version)
    if version.get("pimento_version") != PIMENTO_VERSION:
        raise RuntimeError(f"Expected PIMENTO {PIMENTO_VERSION} version evidence")
    details.update(version)
    status, reason, error = "PASS", "auto_completed_for_review", ""
    try:
        if len(files) != 1 or qc["role"] != role or len(fastqc) != 1 or fastqc[0]["status"] != "PASS":
            raise ValueError("AUTO requires one validated FASTQ and a passing FastQC record")
        file = files[0]
        fastq = Path(file["path"])
        observed = file_metadata(fastq)
        if observed != {key: file.get(key) for key in observed}:
            raise ValueError("FASTQ identity changed since validation")
        argv = ["pimento", "auto", "-i", str(fastq), "-st", "FR", "-o", "result"]
        details["command"] = argv
        # AUTO has no thread option; avoid implicit native-library worker pools.
        environment = {**os.environ, **{key: "1" for key in (
            "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS")}}
        try:
            result = command(argv, log, cwd=reports, env=environment)
            details["exit_code"] = result.returncode
        finally:
            if file_metadata(fastq) != observed:
                raise ValueError("FASTQ identity changed during AUTO")
        details.update(parse_auto(reports))
    except subprocess.CalledProcessError as exc:
        if exc.returncode < 0 or exc.returncode in (126, 127, 130, 137, 143):
            raise
        status, reason, error = "ERROR", "command_failed", command_error(exc, log)
        details["exit_code"] = exc.returncode
    except ValueError as exc:
        status, reason, error = "ERROR", "incomplete_or_invalid_auto", str(exc)
    write_json(smk.output.status, record("pimento_auto", status, reason, log, error_detail=error, **details))


if "snakemake" in globals():
    main(snakemake)
