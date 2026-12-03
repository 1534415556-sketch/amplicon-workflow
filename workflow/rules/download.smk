if config["input"]["mode"] == "sra":
    rule retrieve_sra:
        priority: preprocessing_priority
        input:
            metadata=metadata_path,
        output:
            status=path("work/retrieve/{run}.json"),
        log:
            path("logs/download/{run}.log"),
        params:
            step="retrieve",
            cache_root=path("download"),
            minimum=config["download"]["min_free_gib"],
            max_size=config["download"]["max_size"],
        threads: 1
        resources:
            download_slots=1,
            pre_cpu=lambda wc, threads: threads,
            mem_mb=1024,
        conda:
            env("download")
        script:
            "../scripts/download.py"


    rule convert_fastq:
        priority: preprocessing_priority
        input:
            retrieval=rules.retrieve_sra.output.status,
        output:
            status=path("work/convert/{run}.json"),
        log:
            path("logs/conversion/{run}.log"),
        params:
            step="convert",
            cache_root=path("download"),
            minimum=config["download"]["min_free_gib"],
        threads: 4
        resources:
            conversion_slots=1,
            pre_cpu=lambda wc, threads: threads,
            mem_mb=4096,
        conda:
            env("download")
        script:
            "../scripts/download.py"


rule validate_fastq:
    priority: preprocessing_priority
    input:
        metadata=metadata_path,
        retrieval=lambda wc: [path(f"work/retrieve/{wc.run}.json")] if config["input"]["mode"] == "sra" else [],
        conversion=lambda wc: [path(f"work/convert/{wc.run}.json")] if config["input"]["mode"] == "sra" else [],
    output:
        path("work/validate/{run}.json"),
    log:
        path("logs/fastq_validation/{run}.log"),
    params:
        step="validate_local" if config["input"]["mode"] == "fastq" else "validate",
        cache_root=path("download"),
        output_root=lambda wc, output: str(Path(output[0]).parents[2]),
        settings=config["input"],
        allowed_runs=lambda wc: [wc.run],
        inventory=validation_inventory,
        project=lambda wc: samples()[wc.run]["bioproject"],
        reported_layout=lambda wc: samples()[wc.run]["library_layout"],
        pair_policy=config["input"]["pair_policy"],
        observed=input_observation,
    threads: 1
    resources:
        validation_slots=1,
        pre_cpu=lambda wc, threads: threads,
        mem_mb=512,
    conda:
        env("python")
    script:
        "../scripts/download.py"
