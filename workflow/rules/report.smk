rule qc_reports:
    input:
        *expand(path("reports/{name}"), name=QC_REPORTS),
        path("reports/multiqc/status.json"),


rule summarize_qc:
    input:
        metadata=metadata_path,
        runs=all_run_decisions,
        auto=all_auto_results,
    output:
        expand(path("reports/{name}"), name=QC_REPORTS),
    log:
        path("logs/reports/qc.log"),
    resources:
        mem_mb=1024,
    conda:
        env("python")
    script:
        "../scripts/report.py"


rule summarize_analysis:
    input:
        metadata=metadata_path,
        runs=all_run_decisions,
        projects=all_project_results,
        auto=all_auto_results,
    output:
        expand(path("reports/{name}"), name=ANALYSIS_REPORTS),
    log:
        path("logs/reports/analysis.log"),
    resources:
        mem_mb=1024,
    conda:
        env("python")
    script:
        "../scripts/report.py"


rule multiqc:
    input:
        runs=all_run_decisions,
    output:
        status=path("reports/multiqc/status.json"),
        reports=directory(path("reports/multiqc/output")),
    log:
        path("logs/reports/multiqc.log"),
    resources:
        mem_mb=1024,
    conda:
        env("multiqc")
    script:
        "../scripts/multiqc_report.py"
