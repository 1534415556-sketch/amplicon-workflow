checkpoint prepare_metadata:
    input:
        accessions=config["input"]["accessions"],
        cache=lambda wc: [config["metadata"]["cache"]] if config["metadata"]["cache"] else [],
    output:
        status=path("work/metadata/status.json"),
        runs=path("work/metadata/runs.tsv"),
        failures=path("reports/metadata_failures.tsv"),
    params:
        settings=config["metadata"],
    log:
        path("logs/metadata.log"),
    resources:
        mem_mb=256,
    conda:
        env("python")
    script:
        "../scripts/fetch_metadata.py"
