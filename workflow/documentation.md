# Workflow behavior

## Design

The repository separates its Snakefile entry point, rule modules, stage environments, configuration, and synthetic test case. This organization follows the Snakemake deployment documentation and template. The test configuration and examples in dadasnake and the test and publication structure of NanoASV informed the engineering design. The workflow reads and analyzes Illumina-style short-read FASTQs using the methods documented here. [Snakemake deployment](https://snakemake.readthedocs.io/en/stable/snakefiles/deployment.html) · [Workflow template](https://github.com/snakemake-workflows/snakemake-workflow-template) · [dadasnake](https://doi.org/10.1093/gigascience/giaa135) · [NanoASV](https://doi.org/10.1093/bioinformatics/btaf089)

## Retrieval, validation and reuse

Retrieve each accession with `prefetch` and verify the accession archive with `vdb-validate`. Use `fasterq-dump --split-3` in per-Run scratch paths, then gzip and validate the resulting FASTQs. Keep compressed files after successful validation. Remove corresponding workflow-owned SRA data only after validation succeeds. Failed retrieval or conversion retains recoverable SRA data for resumption.

Recognized legacy validation and download status files are checked before reuse. Verify FASTQ gzip integrity and record structure, recompute the read counts and layout, and fingerprint the adopted paths. A legacy success or legacy layout-review marker alone is insufficient. References to adopted data depend on the underlying validated files remaining available. A legacy Run that is still being handled by the older downloader is pending until its input is stable.

| Observed layout | Interpretation |
| --- | --- |
| `SE` | One single-end FASTQ |
| `PE` | Both mate FASTQs with matching record counts |
| `PE_WITH_ORPHAN` | Both mate FASTQs plus an independent unpaired FASTQ |
| `R1_ONLY`, `R2_ONLY` | Only one expected mate |
| `PAIR_MISMATCH` | Mate record counts differ |
| `INCOMPLETE` | Missing or structurally invalid FASTQ evidence |

Retain orphan diagnostics in the reports. An intact pair can proceed with its validated mates when their required screens pass. Use the archive-reported layout and the observed evidence as distinct fields.

## Pre-analysis QC

FastQC saves full HTML and ZIP outputs whenever available. Its workflow decision uses only the single `Adapter Content` summary row. In PIMENTO, each analysis FASTQ requires all applicable modes and valid outputs. For SE, the original and reverse-complement sequences are both screened in merged mode, with only the original FASTQ retained as analysis input. Every screened FASTQ receives ATP on its original orientation. ATP reports end conservation as binary calls.

The PIMENTO STD command uses `-m 0.50` and the built-in library. PIMENTO 1.0.3 uses the threshold to select its reported primer matches. The library-wide proportions file, selected-primer FASTA and selected-primer report are retained. An empty selected report is accepted as negative only if execution succeeded and the required set of reports is valid.

| Status | Interpretation |
| --- | --- |
| `PASS` | Completed with evidence meeting the stage's acceptance criteria |
| `ERROR` | An accession- or group-specific stage failure, including malformed or missing evidence |
| `REVIEW` | Evidence requiring a manual decision, such as a missing mate or positive screen |
| `PENDING` | Awaiting an external condition or safe retry |
| `NOT_RUN` | The stage was inapplicable or an earlier gate prevented execution |

Commands and their exit codes are recorded in the stage logs. Issue tables include `run_accession`, `bioproject`, `analysis_group`, `stage`, `role`, `status`, `reason`, `error_detail`, `log_path`, `mode`, and `diagnostic_only`. A group-level error may have a blank `run_accession`. A project with a Run marked `PENDING` remains pending until that Run receives a terminal decision.

## saMBA integration

The fixed saMBA Git revision is `1105daf66e56e2b2e85f79d25231d470c6a5cf48`. The workflow prepares a runtime copy from that revision, preserving the upstream license. It applies the following limited changes to the PE and SE R scripts.

- Retain the matrix shape when filtering zero-read samples with `drop = FALSE`. This preserves downstream indexing when one sample remains.
- Replace active DADA2 `multithread=TRUE` values with the allocated `SAMBA_THREADS` setting. This implements the scheduler's thread limit without changing filtering, denoising, merging, or taxonomy settings.

On Linux with `taskset` available, the saMBA process and its children also inherit a CPU affinity mask limited by the assigned thread count. The workflow records the launch command and allocated threads in the group log.

The native `accessions.tsv` uses the columns `project` and `srr`. `project` holds the group identifier, such as `PRJNA000001__PE`, and `srr` holds the Run accession. The workflow retains the original BioProject separately and stages the FASTQs as symlinks in saMBA's `00.rawdata` directory.

```bash
bash bin/samba.sh -i accessions.tsv -o output_directory -r reference_database -a
```

The pinned implementation filters with `trimLeft=0`, `trimRight=0`, `minLen=50`, `maxLen=Inf`, `maxN=0`, `rm.phix=TRUE` and `truncQ=0`. It learns errors within each group with `nbases=1e8`, denoises samples individually, merges PE reads with `minOverlap=20`, removes chimeras by consensus, and assigns taxonomy with `tryRC=TRUE`. Refer to the pinned source for the full author-defined parameters.

The first QC threshold is a group-wide nonchimera-to-input reads ratio of at least 50%. The second requires fewer than five samples above 25% chimeric reads among the first ten with merged reads for PE or denoised forward reads for SE. PE QC failure triggers the author's R1-only analysis. A failed final SE QC is reported as a group failure. An analysis decision checks `logs/QC_report.log` or the applicable `logs/QC_report_rerun.log`, the reads-tracking table for that layout, `outputs/ASV_count_table.tsv`, `outputs/ASVs.fa` and `outputs/genus_count_table.tsv`. Reads-tracking evidence is used to report samples lost during processing.

## Manual analysis

Start from the per-group native accession table or the aggregate membership report. Use the original layout-appropriate files in `fastq_ready_auto.tsv` and append reviewed inputs to the accession table for the complete group. Arrange these reads in the native saMBA directory structure, reuse the fixed source and reference, and run the complete group in a new output directory. Preserve the group list and file fingerprints with each analysis.

## Tests

The GitHub Actions workflow checks Python and shell syntax, lints the Snakemake rules, and exercises the DAG with synthetic FASTQs and deterministic command fixtures. To repeat the checks in an environment with the workflow controller and pytest installed, run the same commands from the repository root.

```bash
python -m compileall -q workflow/scripts .test
snakemake --snakefile workflow/Snakefile --lint
python -m pytest -q .test
```
