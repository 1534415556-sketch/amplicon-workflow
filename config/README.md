# Configuration and operations

## Input modes

Both `sra` and `fastq` require the same Run accession list. Use one `SRR`, `ERR` or `DRR` accession per line; an optional `run_accession` header, blank lines and `#` comments are accepted. The workflow deduplicates entries without merging Runs belonging to the same BioSample.

```yaml
input:
  mode: sra
  accessions: accessions.txt
  fastq_dir: ""
  fastq_map: ""
  pair_policy: review
metadata:
  cache: ""
  timeout: 30
  retries: 3
```

In `sra` mode, leave `fastq_dir` and `fastq_map` empty. In `fastq` mode, set exactly one of them. Relative configuration paths are resolved from the workflow's working directory. The [batch launcher](../workflow/batch-operations.md) resolves input locations and creates immutable configuration and profile snapshots for each batch.

## Local FASTQ input

Directory discovery recognizes `.fastq.gz` and `.fq.gz` files in either a flat directory or a Run-named subdirectory:

```text
fastq/
├── SRR123_1.fastq.gz
├── SRR123_2.fastq.gz
└── ERR456/
    └── ERR456.fastq.gz
```

For each listed Run, unnumbered files denote SE reads, and `_1` / `_2` denote R1 / R2. An unnumbered file alongside mates is recorded as ORPHAN. Conflicting files in both locations, duplicate roles and ambiguous assignments are reported rather than chosen arbitrarily. Runs outside the accession list are not included.

For other filenames or explicit roles, supply a UTF-8 TSV through `input.fastq_map` or `--fastq-map`:

```tsv
run_accession	role	path
SRR123	R1	reads/sample_forward.fastq.gz
SRR123	R2	reads/sample_reverse.fastq.gz
ERR456	SE	reads/single.fastq.gz
```

The required columns are `run_accession`, `role` and `path`. Supported roles are `SE`, `R1`, `R2` and `ORPHAN`. Relative file paths are resolved against the mapping table's directory. Use `ORPHAN`, rather than `SE`, for an unpaired file accompanying a pair. One physical FASTQ cannot supply multiple roles or requested Runs.

Local files require no previous `validated.json` or downloader status. The workflow reads the original files, checks their full integrity, and creates its own validation records. It does not move, rename, modify, remove or copy the original FASTQs. Original files must remain available throughout analysis. Inputs inside the workflow's writable output tree are rejected after symlink resolution; use separate input and output locations. Missing or invalid local files produce terminal errors without invoking SRA retrieval or conversion.

## Pairing policy

The default `input.pair_policy: review` sends `R1_ONLY`, `R2_ONLY` and `PAIR_MISMATCH` to manual review. `r1_as_se` permits independently valid R1 reads from `R1_ONLY` or `PAIR_MISMATCH` to proceed as SE. R2-only input is never promoted automatically, and a structurally corrupt input is not repaired by this policy.

The workflow preserves the observed layout, original FASTQ roles, effective analysis layout and downgrade reason. R1-as-SE receives SE PIMENTO screening, including original and reverse-complement `--merged` tests, and is staged with SE naming for saMBA without renaming the original file. Intact PE pairs remain PE. Orphans are reported independently and excluded from the normal PE analysis.

## Metadata cache

The shared checkpoint calls [fetch_metadata.py](../workflow/scripts/fetch_metadata.py) using ENA's fixed `run_accession,study_accession,library_layout` fields. Its normalized `work/metadata/runs.tsv` has these columns:

```tsv
run_accession	bioproject	library_layout
SRR123	PRJNA456	PAIRED
ERR456	PRJEB789	SINGLE
```

`metadata.cache` may point to a previously verified table in this format. The batch launcher accepts it through `--metadata-cache runs.tsv` and snapshots it. Cache columns may include additional fields, but the three required columns and every row must be valid and unambiguous. Library layout is `PAIRED`, `SINGLE` or blank. Only verified `PRJNA`, `PRJEB` or `PRJDB` values are accepted as BioProjects; an ENA response containing only an `SRP`, `ERP` or `DRP` Study accession is reported for resolution.

A complete cache serves the requested list without network access. A partial cache queries only missing Runs. Successful queries are atomically saved in the workflow-owned `.runs.tsv.successful.tsv` sidecar, so retrying the metadata checkpoint preserves successes even if an interrupted declared output was removed. External cache files remain read-only. Conflicting caches or malformed tables stop the task; they are not silently overwritten or treated as sample QC failures.

`metadata.timeout` is a positive finite request timeout in seconds. `metadata.retries` is the **total number of attempts**, from 1 to 10; the default is 3. Transient network errors, HTTP 429 and HTTP 5xx receive bounded backoff. Invalid accessions, malformed responses and unresolved Runs appear in `reports/metadata_failures.tsv` while resolved Runs continue. An input list remains required in both modes: the cache is not a third input mode.

## Software and reference

Copy [config.yaml](config.yaml) to an ignored file such as `config/site.local.yaml` and configure:

| Setting | Purpose |
| --- | --- |
| `output_dir` | Workflow-managed results root; the launcher sets `BATCH/workflow/` |
| `download.min_free_gib` | Free-space guard before retrieval, conversion and saMBA analysis |
| `download.max_size` | `prefetch --max-size` value; `u` means unlimited |
| `samba.source` | Git checkout of the fixed upstream saMBA revision |
| `samba.reference` | Complete SILVA 138.2 SSURef NR99 to-genus DADA2 training FASTA, gzip-compressed |
| `samba.reference_sha256`, `samba.reference_md5` | Expected reference digests; at least one is required |
| `samba.commit` | Exact upstream commit used for analysis |
| `environments` | Optional per-stage Conda overrides |

The formatted [SILVA 138.2 release](https://zenodo.org/records/14169026) lists MD5 `1764e2a36b4500ccb1c7d5261948a414` for the full training file. Verify integrity and identity before analysis:

```bash
gzip -t resources/silva_nr99_v138.2_toGenus_trainset.fa.gz
md5sum resources/silva_nr99_v138.2_toGenus_trainset.fa.gz
sha256sum resources/silva_nr99_v138.2_toGenus_trainset.fa.gz
```

With Conda deployment enabled, [stage environments](../workflow/envs) can be overridden by installed environment names, absolute prefixes, or alternate environment YAML files. Supported keys are `download`, `fastqc`, `pimento`, `samba`, `multiqc` and `python`. Use absolute paths for alternate YAML definitions. Recipes use Python 3.11 for stage wrappers and Python 3.12 for the controller. The saMBA wrapper also supports an existing Python 3.10 environment through streaming SHA-256 hashing; rebuilding the R environment is unnecessary. A Python 2 environment is unsuitable even when it contains FastQC. With `--no-conda`, the required executables must be available on the controller's `PATH`.

FastQC is fixed at 0.13.0 with Python 3.11 and OpenJDK 11 in its recipe. The recipe was solver-checked for `linux-64` with Python 3.11.9 and OpenJDK 11.0.23. The wrapper requests HTML and ZIP reports without `--noextract`, which this FastQC version no longer accepts. Report parsing and the Adapter Content acceptance rule are unchanged. The existing SeqKit 2.14.0 pin and other package versions are retained. Compatible installed environments can be reused through `environments`; SeqKit continues to use `seq -r -p -j`. Record installed software versions with the [preflight tool](../deploy/README.md).

## Resource budgets

The [default profile](../profiles/local/config.yaml) provides conservative generic settings. Copy it to an ignored directory under `profiles/site/` for site-specific limits. Check the host's allocation, CPU availability, memory, disk and operating policy before choosing values; [deployment tools](../deploy/README.md) collect observations without starting analyses.

Snakemake `cores` limits total declared threads. `pre_cpu` limits the shared CPU budget for heavy pre-analysis rules, while stage slots separately bound retrieval, conversion, validation, FastQC and PIMENTO. saMBA has its own `samba_slots` limit and does not consume `pre_cpu`. Set rule thread allocations with `set-threads`; STD uses two threads. Main rules also request `mem_mb`, with saMBA estimates depending on group size. Leave headroom for other users, the operating system and measurement uncertainty.

saMBA analysis has scheduling priority over pre-analysis work, with project planning and asset preparation next. Priority does not preempt running tasks. CPU and memory budgets must therefore leave space for newly ready groups. Groups are scheduled individually as resources permit; no fixed rounds or artificial splitting of analysis groups are used.

DADA2 receives the allocated thread count through `SAMBA_THREADS`; nested BLAS/OpenMP pools are restricted and RcppParallel receives the allocation. Core placement remains with the host scheduler. These settings and `mem_mb` are scheduling/program limits, **not OS-enforced CPU or memory quotas**. Observe actual process trees and disk I/O. On shared hosts, inherited `nice` / `ionice` priorities may be used according to site policy. If storage becomes saturated, reduce pre-analysis scan and conversion concurrency before increasing analysis concurrency.

## Batch operation and retries

Use [run_batch.sh](../run_batch.sh) for initialization, dry-run, background operation, status, stop, resume and targeted retries. Each batch owns its snapshots, results, logs and `.snakemake` state. Changed input or configuration requires a new batch; corrected Runs must be combined with the full intended group for new DADA2 analysis.

```bash
bash run_batch.sh --batch study-a --runs accessions.txt --mode sra \
  --config config/site.local.yaml --profile profiles/local --dry-run
bash run_batch.sh --batch study-a --resume --background
bash run_batch.sh --batch study-a --status
bash run_batch.sh --batch study-a --stop
```

The launcher serializes controllers sharing a results root through an OS lock. For different results roots sharing one allocation, initialize every batch with the same absolute `--site-lock` path. Do not bypass this protection by starting additional independent controllers.

After fixing a Run-specific issue, use a targeted retry; this reruns recorded failed stages and then refreshes downstream decisions and summaries. Successful stages are not evidence that a recorded `ERROR` or `REVIEW` was accepted.

```bash
bash run_batch.sh --batch study-a --retry SRR123:metadata --background
bash run_batch.sh --batch study-a --retry SRR123:validate --background
```

Run these examples separately, waiting for the preceding controller to exit. See [batch operations](../workflow/batch-operations.md) for exact stage/role selectors, status interpretation, immutable snapshots and safe stopping. Never delete lock files to bypass an active controller.

## Compatibility migration

The [FastQC compatibility migration](../deploy/migration.md) upgrades a stopped
local FASTQ batch through a separate verified checkout, with state backups,
source/configuration fingerprints, an explicit native dry-run and rollback.
It preserves the existing configuration and resource profile. It is limited to
the reviewed FastQC option and equivalent SHA-256 changes; ordinary edits still
require a new batch. Do not update an initialized batch's manifest by hand or
pull into its recorded source checkout to bypass the guard.
