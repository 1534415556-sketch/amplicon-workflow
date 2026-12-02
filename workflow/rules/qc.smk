rule decide_file:
    input:
        fastqc=fastqc_path,
        pimento=primer_inputs,
    output:
        path("work/file-qc/{run}/{role}.json"),
    log:
        path("logs/qc/{run}.{role}.log"),
    conda:
        env("python")
    script:
        "../scripts/decide.py"


rule decide_run:
    input:
        validation=fastq_validation_path,
        files=file_decisions,
    output:
        path("work/run-qc/{run}.json"),
    params:
        sample=lambda wc: SAMPLES[wc.run],
    log:
        path("logs/qc/{run}.log"),
    conda:
        env("python")
    script:
        "../scripts/decide.py"


checkpoint plan_project:
    input:
        runs=lambda wc: run_decisions(PROJECTS[wc.project]),
        assets=samba_asset_inputs,
    output:
        path("work/projects/{project}.json"),
    log:
        path("logs/plans/{project}.log"),
    conda:
        env("python")
    script:
        "../scripts/plan.py"


rule collect_project:
    input:
        plan=project_plan,
        analyses=analysis_targets,
    output:
        path("work/project-status/{project}.json"),
    log:
        path("logs/plans/{project}.collect.log"),
    conda:
        env("python")
    script:
        "../scripts/plan.py"
