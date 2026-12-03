rule pimento_version:
    priority: 90
    output:
        status=path("work/pimento-version.json"),
    params:
        stage="pimento_version",
    log:
        path("logs/pimento/version.log"),
    threads: 1
    resources:
        pimento_slots=1,
        pre_cpu=lambda wc, threads: threads,
        mem_mb=2048,
    conda:
        env("pimento")
    script:
        "../scripts/screen.py"


rule pimento_std:
    priority: preprocessing_priority
    input:
        validation=fastq_validation_path,
        fastqc=lambda wc: fastqc_path(wc),
        version=rules.pimento_version.output.status,
    output:
        status=path("work/pimento/{run}/{role}/{mode}.json"),
        reports=directory(path("pimento/{run}/{role}/{mode}")),
    params:
        stage="pimento_std",
    log:
        path("logs/pimento/{run}/{role}/{mode}.log"),
    wildcard_constraints:
        mode="unmerged|merged|rc_merged",
    threads: 2
    resources:
        pimento_slots=1,
        pre_cpu=lambda wc, threads: threads,
        mem_mb=2048,
    conda:
        env("pimento")
    script:
        "../scripts/screen.py"


rule pimento_atp:
    priority: preprocessing_priority
    input:
        validation=fastq_validation_path,
        fastqc=lambda wc: fastqc_path(wc),
        version=rules.pimento_version.output.status,
    output:
        status=path("work/pimento/{run}/{role}/atp.json"),
        reports=directory(path("pimento/{run}/{role}/atp")),
    params:
        stage="pimento_atp",
    log:
        path("logs/pimento/{run}/{role}/atp.log"),
    threads: 1
    resources:
        pimento_slots=1,
        pre_cpu=lambda wc, threads: threads,
        mem_mb=2048,
    conda:
        env("pimento")
    script:
        "../scripts/screen.py"


rule pimento_auto:
    input:
        validation=fastq_validation_path,
        qc=path("work/file-qc/{run}/{role}.json"),
        version=rules.pimento_version.output.status,
    output:
        status=path("work/pimento/{run}/{role}/auto.json"),
        reports=directory(path("pimento/{run}/{role}/auto")),
    log:
        path("logs/pimento/{run}/{role}/auto.log"),
    threads: 1
    resources:
        pimento_slots=1,
        pre_cpu=lambda wc, threads: threads,
        mem_mb=2048,
    conda:
        env("pimento")
    script:
        "../scripts/pimento_auto.py"
