rule decide_file:
    priority: preprocessing_priority
    input:
        validation=validation_checkpoint,
        fastqc=fastqc_path,
        pimento=primer_inputs,
    params:
        single_end=single_end_screen,
    output:
        path("work/file-qc/{run}/{role}.json"),
    log:
        path("logs/qc/{run}.{role}.log"),
    resources:
        mem_mb=256,
    conda:
        env("python")
    script:
        "../scripts/decide.py"


rule decide_run:
    priority: preprocessing_priority
    input:
        validation=fastq_validation_path,
        files=file_decisions,
    output:
        path("work/run-qc/{run}.json"),
    params:
        sample=lambda wc: samples()[wc.run],
    log:
        path("logs/qc/{run}.log"),
    resources:
        mem_mb=256,
    conda:
        env("python")
    script:
        "../scripts/decide.py"


checkpoint plan_project:
    priority: 90
    input:
        runs=lambda wc: run_decisions(projects()[wc.project]),
        assets=samba_asset_inputs,
    output:
        path("work/projects/{project}.json"),
    log:
        path("logs/plans/{project}.log"),
    resources:
        mem_mb=256,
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
    resources:
        mem_mb=256,
    conda:
        env("python")
    script:
        "../scripts/plan.py"
