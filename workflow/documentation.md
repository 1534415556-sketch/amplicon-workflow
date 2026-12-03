# Workflow behavior

## Design

The repository separates its Snakefile entry point, rule modules, stage environments, configuration and synthetic tests. Organization follows the Snakemake deployment documentation and template; dadasnake and NanoASV inform engineering structure and reproducible testing. Their analysis parameters are not substituted for the fixed saMBA method. The workflow analyzes short-read 16S amplicon FASTQs. [Snakemake deployment](https://snakemake.readthedocs.io/en/stable/snakefiles/deployment.html) · [Workflow template](https://github.com/snakemake-workflows/snakemake-workflow-template) · [dadasnake](https://doi.org/10.1093/gigascience/giaa135) · [NanoASV](https://doi.org/10.1093/bioinformatics/btaf089)

## Shared metadata and input modes

Both SRA accession input and Local FASTQ input require a Run accession list. The ordinary `prepare_metadata` Snakemake target resolves the list through [ENA's file report API](https://ena-docs.readthedocs.io/en/latest/retrieval/programmatic-access/file-reports.html), using exactly `run_accession,study_accession,library_layout`. Returned records must identify the requested Run and a valid `PRJNA`, `PRJEB` or `PRJDB` BioProject. Study accessions beginning with `SRP`, `ERP` or `DRP` are not silently relabeled. Metadata failures produce terminal Run records, allowing other Runs to proceed.

Metadata caching is shared infrastructure, not an independent input mode. Complete caches avoid requests; partial caches and retry caches preserve successful queries. The helper validates tabular structure, accession identity and layout, bounds retries and timeouts, and records query URLs and errors. Invalid configuration or cache tables stop the metadata task. Run the metadata target before parsing the full analysis DAG. That invocation reads the completed metadata into memory once; no additional index manifest is created. After metadata changes, rerun the target and start a fresh full-DAG invocation. See the [configuration guide](../config/README.md#metadata-cache).

In SRA mode, retrieve each Run with `prefetch`, verify it with `vdb-validate`, and use `fasterq-dump --split-3` in a per-Run scratch directory. Gzip and validate the resulting FASTQs. Keep accepted compressed files and remove corresponding workflow-owned SRA archives only after successful validation. Failed retrieval or conversion retains recoverable SRA data. Verified workflow-owned FASTQs can be reused without retrieval.

In Local FASTQ mode, locate only requested Runs using a flat directory, Run subdirectories or a role/path map. Skip `prefetch`, `vdb-validate` and `fasterq-dump` entirely. No historical status marker is required. Read the original files and write workflow validation records under the configured output directory. Missing, corrupt or ambiguously assigned inputs become terminal errors; there is no automatic download fallback. Symlink-resolved input paths must remain outside writable workflow output locations.

## FASTQ validation and layouts

Validation checks gzip integrity, nonempty four-line FASTQ records, sequence/quality length agreement, read counts, and the presence and equal counts of mates. It computes SHA-256 fingerprints and checks that files remain stable during inspection. It does not add per-read identifier matching, read reordering, minimum-length, quality-score or N-content filters. DADA2's author-defined `matchIDs=FALSE` behavior is unchanged.

| Observed layout | Interpretation |
| --- | --- |
| `SE` | One single-end FASTQ |
| `PE` | Both mate FASTQs with matching record counts |
| `PE_WITH_ORPHAN` | Valid mates plus an independent unpaired FASTQ |
| `R1_ONLY`, `R2_ONLY` | Only one expected mate |
| `PAIR_MISMATCH` | Mate record counts differ |
| `INCOMPLETE` | Missing or structurally invalid evidence |

Keep archive-reported layout, observed layout, original file role and effective analysis layout distinct. Intact PE pairs take precedence. Orphans remain diagnostic inputs and are excluded from normal PE analysis.

The default `pair_policy: review` routes pairing anomalies to manual review. With `r1_as_se`, independently valid R1 from `R1_ONLY` or `PAIR_MISMATCH` may proceed as SE. Record the original anomaly and excluded roles. This affects only that Run; intact PE members of its BioProject remain PE. R2-only reads are never used as R1. Corrupt files are not repaired, reordered or trimmed.

## Pre-analysis QC

FastQC 0.13.0 is invoked with `--threads` and `--outdir`, without the removed `--noextract` option. It saves full HTML and ZIP reports. The workflow uses only the `Adapter Content` summary row: `PASS` permits primer screening; `WARN` and `FAIL` require review. `PASS` means that this module did not detect a signal meeting its warning threshold. Program errors and absent or malformed reports are `ERROR`; other FastQC modules do not affect automatic eligibility.

PIMENTO 1.0.3 STD uses the default standard-primer library at `-m 0.50 -t 2`. Normal PE mates are screened separately without `--merged`. SE and R1-as-SE inputs are screened in the original orientation with `--merged`, then screened again with `--merged` after SeqKit generates a temporary reverse complement. The original file and analysis direction remain unchanged. Diagnostic ORPHAN files use unmerged STD detection.

Every FASTQ entering PIMENTO receives ATP (`are_there_primers`) on its original orientation. ATP predicts end conservation as binary calls, not the fraction of primer-containing reads. Required STD modes must all be negative, ATP must be negative at both ends, and necessary reports must be complete. PE requires both mates to pass. Each mode has a separate output directory.

The full library-wide primer proportions, selected-primer FASTA and selected-primer report are retained. An empty selected report counts as negative only when execution succeeded and all necessary outputs are valid. No additional primer-proportion review threshold is applied. Earlier failures yield `NOT_RUN` for skipped detections, never a negative result. The `pimento_auto_candidates.tsv` triage list retains its specific definition: all required STD detections negative with an ATP-positive end.

## AUTO candidate discovery

PIMENTO 1.0.3 AUTO is a separate ordinary per-file rule downstream of the existing file QC record. Any positive required STD mode or positive ATP end triggers one AUTO invocation on that original FASTQ. This applies separately to PE mates, SE, R1-as-SE and diagnostic ORPHAN files. A positive reverse-complement STD detection still triggers AUTO on the original file; AUTO does not create another reverse complement.

```bash
pimento auto -i input.fastq.gz -o result -st FR
```

`FR` requests the author's forward and reverse searches. AUTO does not accept the STD `-m`, `-t` or `--merged` options, so these are not supplied. `F_auto` describes the input FASTQ's 5′ terminal consensus; `R_auto` describes the reverse-complement consensus of its 3′ end, not the paired-read R2 role. The [pinned PIMENTO 1.0.3 source](https://github.com/EBI-Metagenomics/PIMENTO/blob/566359d9581823a15827a9ea13613a5de1cd1ee4/pimento/pimento_cli.py) defines these options and outputs. The author's consensus, window and sampling defaults are retained. Candidates are hypotheses for manual inspection, not instructions to trim automatically.

Each file has `work/pimento/RUN/ROLE/auto.json`, `pimento/RUN/ROLE/auto/` and `logs/pimento/RUN/ROLE/auto.log`. The report directory retains `result_bcv.tsv`, `result_cutoffs.tsv`, `result_chosen_cutoffs.txt` and `result_auto_primers.fasta`. Files without a qualifying positive screen receive `NOT_RUN`. `pimento_auto_results.tsv` records the original Run and file QC status, AUTO status, trigger evidence, candidate sequences, selected cutoffs, base-conservation evidence and output paths. Its `candidates_json`, `base_conservation_json` and `trigger_evidence_json` fields retain structured evidence. `manual_review_runs.tsv` adds an `auto_details` JSON list containing these records for each file role. AUTO errors appear as diagnostic records in failure reports. An AUTO `PASS` means that discovery completed with valid output, not that the original FASTQ passed primer QC. No AUTO result changes the existing Run decision or analysis membership.

AUTO provides terminal base-conservation values and candidate cutoffs, not a primer/read matching fraction. Preserve its `window_mean_base_conservation` values as reported, without converting them into read-matching percentages. The `read_match_proportion` output field is empty because the software does not supply that measurement. STD matching-proportion reports remain available separately; no extra matching calculation or threshold is introduced.

Nonzero exits and missing or malformed output are `ERROR`, including the upstream AUTO cutoff-search failure when it cannot establish a qualifying terminal pattern. They are never interpreted as negative primer evidence. Candidate discovery is a reporting branch: it may finish after a project's eligible Runs enter saMBA. Only dataset reports wait for its output.

## Status and project scheduling

Validation, FastQC and PIMENTO use ordinary per-Run, per-file and per-mode rules.
Tasks inspect upstream QC records before invoking tools. Inapplicable detection
modes produce an explicit `NOT_RUN`; required detections that did not run cannot
count as negative. This retains streaming execution without per-Run or per-file
checkpoints. The project plan is the single remaining checkpoint layer, used to
resolve final group membership and signed analysis paths.


| Status | Interpretation |
| --- | --- |
| `PASS` | Completed with evidence meeting the stage's criteria |
| `ERROR` | Run- or group-specific execution failure or missing/invalid evidence |
| `REVIEW` | Evidence requiring a manual decision |
| `PENDING` | A genuine unresolved external condition |
| `NOT_RUN` | Inapplicable or prevented by an earlier gate |

Commands and exit codes are retained in stage logs; metadata logs record HTTP requests and query outcomes. Issue tables include `run_accession`, `bioproject`, `analysis_group`, `stage`, `role`, `status`, `reason`, `error_detail`, `log_path`, `mode` and `diagnostic_only`. Unknown BioProjects and group-level Run fields remain blank when appropriate. Missing software, an invalid reference or malformed configuration is a system error, not a normal QC rejection.

Runs are grouped by BioProject and effective sequencing layout (PE or SE). When all listed members of a project reach a terminal QC decision, eligible members form `PROJECT__PE` and `PROJECT__SE` groups. A truly pending member keeps that project waiting; known missing local files are terminal. Other projects need not wait. Failed metadata cannot be assigned to a BioProject and is reported separately.

Unlike upstream saMBA's layout detection across its supplied project, the workflow first separates eligible PE and SE Runs. It never splits one complete group into smaller jobs for throughput or combines distinct BioProjects. Users must assess mixed amplicon regions or protocols within a BioProject; no region-inference module is added.

Snakemake schedules saMBA above pre-analysis tasks, with group planning and software/reference preparation next. Shared `pre_cpu`, per-stage slot and memory budgets reserve scheduling capacity for analysis. Preprocessing uses deterministic project priorities (1–80): two smaller projects, then one larger project, repeated. This starts large projects early while making compact projects ready for analysis. Shared PIMENTO software verification also has priority 90. Priority does not preempt running jobs. Ready groups proceed individually as resources become available, without fixed rounds or a dataset-wide QC barrier. AUTO, MultiQC and dataset summaries are reporting tasks rather than analysis gates.

## saMBA integration

The fixed upstream revision is `1105daf66e56e2b2e85f79d25231d470c6a5cf48`. The workflow prepares a runtime copy from committed source and preserves its license. Compatibility patch revision 2 makes these limited changes:

- Retain matrix dimensions when filtering zero-read samples: `out <- out[out[, "reads.out"] > 0, , drop = FALSE]` in PE and SE scripts.
- Replace active DADA2 `multithread=TRUE` arguments with the allocated `SAMBA_THREADS` value.
- Use a separate `filtered_se` directory for SE processing, avoiding reuse of PE filtered files during the author's fallback.
- Preserve the initial PE `dada2.log` by writing fallback execution to `dada2_rerun.log`.

The upstream and patched source hashes, patch definitions and resource policy are recorded with analysis assets and included in group identity. The original filtering, error-learning, denoising, merging, taxonomy settings, seed and sample order are preserved.

The wrapper passes allocated threads to DADA2 and RcppParallel, limits nested BLAS/OpenMP worker pools, and leaves physical CPU placement to the host scheduler. It inherits any existing scheduler affinity rather than assigning cores from a signature hash. These controls are not an OS-enforced CPU quota. Group logs record resource settings, and `runtime.json` records the observed wrapper process identity and lifecycle for status reporting.

The native `accessions.tsv` uses `project` and `srr` columns. `project` holds a group ID such as `PRJNA000001__PE`, while the original BioProject remains a separate field. FASTQs are staged as symlinks in saMBA's `00.rawdata` directory. R1-as-SE uses a suitable single-end link name; original files are unchanged.

```bash
bash bin/samba.sh -i accessions.tsv -o output_directory -r reference_database -a
```

The pinned implementation filters with `trimLeft=0`, `trimRight=0`, `minLen=50`, `maxLen=Inf`, `maxN=0`, `rm.phix=TRUE` and `truncQ=0`. It learns errors within each group with `nbases=1e8`, denoises samples individually, merges PE reads with `minOverlap=20`, removes chimeras by consensus, and assigns taxonomy with `tryRC=TRUE`. R 4.3.3, DADA2 1.30.0, tidyverse 2.0.0 and the complete SILVA 138.2 NR99 to-genus training reference define the software/reference baseline. No FIGARO, fixed truncation length or extra maximum expected-error filter is added.

QC1 requires a group-wide nonchimera-to-input reads ratio of at least 50%. QC2 requires fewer than five samples above 25% chimeric reads among the first ten with merged reads for PE or denoised forward reads for SE. PE QC failure triggers the author's whole-group R1-only SE analysis. A failed final SE QC is recorded as a group failure.

Success requires final `logs/QC_report.log` or `logs/QC_report_rerun.log`, the layout-appropriate reads-tracking table, `outputs/ASV_count_table.tsv`, `outputs/ASVs.fa` and `outputs/genus_count_table.tsv`. The wrapper checks evidence beyond the shell exit code and reports lost Runs using reads tracking. Native outputs, including RDS files and both analysis logs, are preserved.

## Manual analysis

Use the per-group native accession table, aggregate membership report and `fastq_ready_auto.tsv` to prepare reviewed inputs. Reanalyze reviewed and previously eligible Runs as a complete group in a new output directory or batch. Error learning and project QC depend on membership; independent batches cannot be silently appended as an equivalent analysis.

Preserve input membership, effective layout, file fingerprints, reference identity, software versions and method parameters. Changes to signed group inputs or methods produce a new analysis version. The workflow does not encapsulate manual trimming or downstream abundance integration and diversity analyses. AUTO candidate discovery supplies evidence for manual inspection only.

## Python compatibility

The saMBA wrapper and shared file helpers support Python 3.10. SHA-256 is computed incrementally over binary chunks, producing the same digest as hashing the complete byte stream without requiring `hashlib.file_digest` (introduced in [Python 3.11](https://docs.python.org/3.11/library/hashlib.html#hashlib.file_digest)). Existing FASTQ and reference digests remain valid; this change does not alter analysis signatures or DADA2 settings. The Snakemake and stage environment recipes keep their declared Python versions.

## Tests

GitHub Actions checks Python and shell syntax, Snakemake lint, and offline tests using synthetic FASTQs and deterministic tool fixtures. Tests exercise both input modes, metadata caching/failure, local file protection, layout policy, screening branches, AUTO triggers and diagnostic failures, saMBA result validation, resource declarations, native restart and targeted retries. An additional Python 3.10 job tests shared checksums and saMBA wrapper behavior without installing or modifying R packages. Tests do not download production datasets or reference databases and do not establish biological equivalence on real datasets.

```bash
python -m compileall -q workflow/scripts .test
snakemake --snakefile workflow/Snakefile --lint
python -m pytest -q .test
```

Use a separate results directory for real-data validation and retain the software, input and reference identities with the observations. [Native operations](../config/README.md#running-and-retrying) · [Checkout updates and host inventory](../deploy/README.md)
