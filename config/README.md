# Configuration and operations

## Input table

Set `samples` to a UTF-8 TSV with unique `run_accession` values and a `bioproject` column. An optional `library_layout` column stores `PAIRED` or `SINGLE` as reported by the archive. Leave it blank when the reported value is unavailable. If enriching the table with ENA metadata, request explicit Portal API fields such as `run_accession,study_accession,library_layout` and verify that the project values are BioProject accessions.

Resolve relative paths from the workflow's working directory. Use a separate `output_dir` for each independent dataset or test.

## Site settings

Copy [config.yaml](config.yaml) to an ignored local file such as `config/site.local.yaml`. The key settings are as follows.

| Setting | Purpose |
| --- | --- |
| `samples` | Input Run TSV path |
| `output_dir` | Workflow-managed results root |
| `download.min_free_gib` | Minimum free disk space checked before SRA retrieval, FASTQ conversion and saMBA analysis |
| `download.max_size` | Limit passed to `prefetch --max-size`; `u` uses the toolkit's unlimited option |
| `download.legacy_root` | Optional path to validated results from an earlier downloader |
| `download.allow_legacy_missing` | Allow new retrieval for Runs absent from the legacy tree; review active legacy tasks before enabling |
| `samba.source` | Local Git checkout containing the fixed upstream saMBA revision |
| `samba.reference` | Complete SILVA 138.2 SSURef NR99 to-genus DADA2 training FASTA, gzip-compressed |
| `samba.reference_sha256`, `samba.reference_md5` | Expected reference digests for identity checks, with at least one required |
| `samba.commit` | Exact upstream saMBA commit used for the analysis |
| `environments` | Optional per-stage Conda environment overrides |

Use the versioned upstream saMBA source and the full training file for an analysis intended to reproduce the documented method. The formatted SILVA 138.2 download associated with [Zenodo record 14169026](https://zenodo.org/records/14169026) lists MD5 `1764e2a36b4500ccb1c7d5261948a414`. For a local file, check the gzip stream and record the digest.

```bash
gzip -t resources/silva_nr99_v138.2_toGenus_trainset.fa.gz
md5sum resources/silva_nr99_v138.2_toGenus_trainset.fa.gz
sha256sum resources/silva_nr99_v138.2_toGenus_trainset.fa.gz
```

The default per-stage Conda definitions are in [workflow/envs](../workflow/envs). With `--software-deployment-method conda`, environment overrides may reference installed names, absolute environment prefixes, or alternate environment YAML files. Use absolute paths for alternate YAML files to make their location unambiguous. Supported stages are `download`, `fastqc`, `pimento`, `samba`, `multiqc` and `python`. With deployment disabled, the executables must be available on the workflow process's `PATH`.

## Resource limits

The [local profile](../profiles/local/config.yaml) sets CPU capacity and independent job limits for retrieval, conversion, FastQC, PIMENTO and saMBA. Copy it to an ignored directory under `profiles/site/` for host-specific values. Use Snakemake's `set-threads` to tune individual rules, for example `convert_fastq`, `pimento_std` and `samba_analysis`. Set `download.min_free_gib` to protect the volume and reserve additional disk space for concurrent conversion scratch files and growing outputs.

On shared Linux hosts, a prefix such as `nice -n 10 ionice -c 2 -n 7` sets inherited scheduling priorities when those commands are available.

## Background operation

Open a persistent shell with `tmux new -s amplicon`, activate the controller, and start Snakemake with logging. Detach with `Ctrl-b d`.

```bash
mkdir -p logs
set -o pipefail
snakemake --profile profiles/local --software-deployment-method conda \
  --configfile config/site.local.yaml 2>&1 | tee -a logs/snakemake.log
```

Use `tail -f logs/snakemake.log` for progress and `tmux attach -t amplicon` to return. Enter `Ctrl-C` once in that session when stopping. Wait for Snakemake and its jobs to exit before resuming or reusing their output paths. The same invocation resumes existing jobs. Keep Snakemake's working-directory lock enabled. If a crash leaves a stale lock, verify that the original controller and its jobs are gone, then use `--unlock` with the same configuration before starting again.

## Retrying a Run

A retryable Run issue is written as a terminal or pending status to let independent work proceed. To rerun a recorded stage, target its status file and force the relevant rule, then repeat the full workflow invocation. Substitute the output root and a Run from the reports.

```bash
snakemake --profile profiles/local --software-deployment-method conda \
  --configfile config/site.local.yaml --forcerun retrieve_sra -- \
  results/work/retrieve/SRR000001.json
snakemake --profile profiles/local --software-deployment-method conda \
  --configfile config/site.local.yaml
```

For a conversion or validation retry, use `convert_fastq` with `work/convert/RUN.json` or `validate_fastq` with `work/validate/RUN.json`. A per-file FastQC or PIMENTO report can be retried by targeting its status path with the corresponding rule. Resolve environmental failures before retrying stage jobs.

To retry an unchanged saMBA group after resolving an error, force `samba_analysis` against the signed group's `status.json`. Repeat the full workflow to refresh summary reports.

## Existing FASTQs

Point `download.legacy_root` to the older run directory and keep the new output root separate. The adapter checks recognized validation records and revalidates the compressed FASTQ contents, layout and file fingerprints before adoption. A missing or unreadable legacy record is reported for follow-up. Keep the legacy tree and its lock in place during inspection. Accepted reads are reused by the new workflow. [Legacy handling and QC status](../workflow/documentation.md)
