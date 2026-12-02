rule retrieve_sra:
    input:
        observed=observed_fastq_inputs,
    output:
        status=path("work/retrieve/{run}.json"),
    log:
        path("logs/download/{run}.log"),
    params:
        step="retrieve",
        cache_root=path("download"),
        legacy_root=config["download"]["legacy_root"],
        allow_legacy_missing=config["download"]["allow_legacy_missing"],
        minimum=config["download"]["min_free_gib"],
        max_size=config["download"]["max_size"],
    resources:
        download_slots=1,
    conda:
        env("download")
    script:
        "../scripts/download.py"


rule convert_fastq:
    input:
        retrieval=rules.retrieve_sra.output.status,
    output:
        status=path("work/convert/{run}.json"),
    log:
        path("logs/conversion/{run}.log"),
    params:
        step="convert",
        cache_root=path("download"),
        legacy_root=config["download"]["legacy_root"],
        minimum=config["download"]["min_free_gib"],
    threads: 4
    resources:
        conversion_slots=1,
    conda:
        env("download")
    script:
        "../scripts/download.py"


checkpoint validate_fastq:
    input:
        retrieval=rules.retrieve_sra.output.status,
        conversion=rules.convert_fastq.output.status,
        observed=observed_fastq_inputs,
    output:
        path("work/validate/{run}.json"),
    log:
        path("logs/fastq_validation/{run}.log"),
    params:
        step="validate",
        cache_root=path("download"),
        legacy_root=config["download"]["legacy_root"],
        project=lambda wc: SAMPLES[wc.run]["bioproject"],
        reported_layout=lambda wc: SAMPLES[wc.run]["library_layout"],
        cache_observation=observe_owned_fastqs,
    conda:
        env("download")
    script:
        "../scripts/download.py"
