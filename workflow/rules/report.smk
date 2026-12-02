rule qc_reports:
    input:
        *expand(path("reports/{name}"), name=QC_REPORTS),
        path("reports/multiqc/status.json"),


rule summarize_qc:
    input:
        runs=run_decisions(sorted(SAMPLES)),
    output:
        expand(path("reports/{name}"), name=QC_REPORTS),
    log:
        path("logs/reports/qc.log"),
    conda:
        env("python")
    script:
        "../scripts/report.py"


rule summarize_analysis:
    input:
        runs=run_decisions(sorted(SAMPLES)),
        projects=expand(path("work/project-status/{project}.json"), project=PROJECTS),
    output:
        expand(path("reports/{name}"), name=ANALYSIS_REPORTS),
    log:
        path("logs/reports/analysis.log"),
    conda:
        env("python")
    script:
        "../scripts/report.py"


rule multiqc:
    input:
        runs=run_decisions(sorted(SAMPLES)),
    output:
        status=path("reports/multiqc/status.json"),
        reports=directory(path("reports/multiqc/output")),
    log:
        path("logs/reports/multiqc.log"),
    conda:
        env("multiqc")
    script:
        "../scripts/multiqc_report.py"
