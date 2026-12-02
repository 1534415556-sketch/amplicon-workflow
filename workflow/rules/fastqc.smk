checkpoint fastqc:
    input:
        fastq=fastq_input,
        validation=lambda wc: fastq_validation_path(wc),
    output:
        status=path("work/fastqc/{run}/{role}.json"),
        reports=directory(path("fastqc/{run}/{role}")),
    params:
        stage="fastqc",
    log:
        path("logs/fastqc/{run}/{role}.log"),
    threads: 1
    resources:
        fastqc_slots=1,
    conda:
        env("fastqc")
    script:
        "../scripts/screen.py"
