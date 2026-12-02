"""Aggregate FastQC archives independently of workflow eligibility."""

import subprocess
import tempfile
from pathlib import Path

from common import command, read_json, record, write_json


if "snakemake" in globals():
    log = Path(snakemake.log[0])
    output = Path(snakemake.output.status)
    reports = Path(snakemake.output.reports)
    reports.mkdir(parents=True, exist_ok=True)
    archives = sorted({
        screen["zip_path"]
        for name in snakemake.input.runs
        for item in read_json(name)["file_decisions"]
        for screen in item["screens"]
        if screen.get("zip_path")
    })
    version = ""
    details = ""
    if archives:
        version = command(["multiqc", "--version"], log, capture=True).stdout.strip()
        try:
            with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8", dir=output.parent) as files:
                files.writelines(f"{archive}\n" for archive in archives)
                files.flush()
                command(["multiqc", "--force", "--module", "fastqc",
                         "--outdir", reports, "--file-list", files.name], log)
            if not (reports / "multiqc_report.html").is_file():
                raise ValueError("MultiQC report HTML is missing")
            status, reason = "PASS", "fastqc_reports_aggregated"
        except (subprocess.CalledProcessError, ValueError) as exc:
            status, reason, details = "ERROR", "multiqc_report_error", str(exc)
    else:
        status, reason = "NOT_RUN", "no_fastqc_archives"
        log.parent.mkdir(parents=True, exist_ok=True)
        log.write_text("No FastQC archives\n", encoding="utf-8")
    write_json(output, record("multiqc", status, reason, log, error_detail=details,
                              version=version, archive_count=len(archives), report_dir=str(reports)))
