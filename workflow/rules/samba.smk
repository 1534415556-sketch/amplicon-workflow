rule samba_assets:
    priority: 90
    input:
        source=samba_checkout_inputs,
        reference=lambda wc: config["samba"]["reference"],
    output:
        path("work/samba-assets.json"),
    params:
        operation="assets",
        settings=config["samba"],
    log:
        path("logs/samba-assets.log"),
    resources:
        mem_mb=1024,
    conda:
        env("samba")
    script:
        "../scripts/samba.py"


rule samba_analysis:
    priority: 100
    input:
        plan=lambda wc: path(f"work/projects/{wc.project}.json"),
        fastqs=samba_fastq_inputs,
        software=samba_asset_inputs,
    output:
        path("analysis/{project}__{layout}/{signature}/status.json"),
    params:
        operation="analysis",
        min_free_gib=config["download"]["min_free_gib"],
    log:
        path("logs/samba/{project}__{layout}/{signature}.log"),
    threads: 4
    resources:
        samba_slots=1,
        mem_mb=samba_memory,
    conda:
        env("samba")
    script:
        "../scripts/samba.py"
