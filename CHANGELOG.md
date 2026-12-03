# Changelog

## Unreleased

- Add PIMENTO AUTO candidate discovery as an independent per-file reporting branch after a positive STD or ATP screen, preserving existing QC decisions and saMBA membership.
- Report AUTO candidates, terminal base-conservation evidence, output paths and diagnostic failures while retaining the narrower STD-negative/ATP-positive triage list.

- Use native Snakemake commands for preparation, execution, restart and targeted retries; remove the custom batch controller and migration/deployment wrappers.
- Replace per-Run and per-file checkpoints with ordinary status-aware rules; retain one project planning checkpoint layer and existing signed analysis outputs.
- Reuse completed metadata as the input index and cache local input lookup within each invocation.
- Pin FastQC 0.13.0 and remove its unsupported `--noextract` option; retain HTML/ZIP parsing and Adapter Content criteria.
- Support existing Python 3.10 saMBA environments with equivalent streaming SHA-256 hashing and a dedicated compatibility test job.

- Correct the SeqKit reverse-complement thread option and verify changed input fingerprints before saMBA.
- Add two accession-driven input modes: SRA retrieval and read-only local FASTQs.
- Integrate the ENA metadata helper into the native DAG with validated caches, bounded retries and per-Run failures.
- Support flat or Run-organized FASTQ directories and explicit role/path maps without prior validation markers.
- Add a documented R1-as-SE pairing policy while preserving observed layouts and original file roles.
- Reserve pre-analysis CPU and memory budgets and prioritize ready saMBA groups through native Snakemake resources.
- Remove signature-based CPU placement, limit nested worker pools, and preserve PE filtering and logs during SE fallback.
- Extend offline tests and document optional host checks, input provenance and analysis-group reproducibility.

## Initial workflow

- Refresh the README layout and provide a reproducible rendering of the native rule graph.
- Retrieve SRA Runs, convert them to FASTQ, and validate file integrity and layout.
- Screen reports from FastQC and PIMENTO and record stage-specific results.
- Run saMBA analysis for eligible groups and write signed input manifests and outputs.
- Provide standard configuration, stage environments, and a synthetic workflow test.
