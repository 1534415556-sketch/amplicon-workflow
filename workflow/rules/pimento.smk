rule pimento_version:
    output:
        status=path("work/pimento-version.json"),
    params:
        stage="pimento_version",
    log:
        path("logs/pimento/version.log"),
    threads: 1
    resources:
        pimento_slots=1,
    conda:
        env("pimento")
    script:
        "../scripts/screen.py"


rule pimento_std:
    input:
        fastq=fastq_input,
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
    conda:
        env("pimento")
    script:
        "../scripts/screen.py"


rule pimento_atp:
    input:
        fastq=fastq_input,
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
    conda:
        env("pimento")
    script:
        "../scripts/screen.py"
