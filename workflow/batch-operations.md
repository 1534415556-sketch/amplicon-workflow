# Batch operations

`run_batch.sh` supervises native Snakemake; it does not schedule individual jobs.
Use the workflow controller environment, including PyYAML. Both modes require
one SRR, ERR or DRR accession per line. Repeated accessions are deduplicated.
Metadata fetching remains a normal workflow checkpoint.
An optional `run_accession` header and comments are accepted. Invalid individual
accessions become metadata errors; malformed multi-column lists are rejected.

```bash
bash run_batch.sh --batch study-a --runs accessions.txt --mode sra \
  --results-root /path/to/results --config /path/to/site.local.yaml \
  --profile /path/to/site-profile --background

bash run_batch.sh --batch study-b --runs accessions.txt --mode fastq \
  --fastq-dir /path/to/fastq --results-root /path/to/results \
  --config /path/to/site.local.yaml --profile /path/to/site-profile --dry-run
```

Use `--fastq-map files.tsv` instead of `--fastq-dir` for explicit
`run_accession`, `role`, `path` mappings. Relative FASTQ map paths are interpreted
relative to the original mapping table. `--metadata-cache runs.tsv` snapshots
an existing metadata table; it is a cache, not an input mode. `--pair-policy`
selects `review` or `r1_as_se`; otherwise the site/default configuration is used.
`--no-conda` disables automatic Conda deployment and requires stage executables
on `PATH`. Environment names/prefixes can otherwise be specified in the site
configuration. `AMPLICON_CONTROLLER_PYTHON` may select the Python interpreter.

Each batch contains immutable `accessions.txt`, `local.yaml`, `batch.json`, and
`profile/config.yaml` snapshots, plus optional metadata and FASTQ-map snapshots.
Results and `.snakemake` state live in `BATCH/workflow/`. Inputs/configuration
cannot be replaced during resume: use a new batch for changed inputs or resource
settings. Executable workflow sources are fingerprinted; restore the recorded
source version or initialize a new batch after a code/environment-definition
update. Status inspection and safe stopping remain available if a snapshot was
accidentally edited. Large FASTQs are referenced, never copied by the launcher. If manual
corrections add Runs to a BioProject, the new batch must include the complete
analysis group; independent DADA2 outputs cannot be appended as an equivalent
analysis.

By default a new batch requires a nonexistent directory. `--attach-existing`
allows initialization under an existing directory only when all launcher-owned
paths, including `workflow/`, are absent. It never adopts or overwrites existing
workflow state. This can preserve older downloader files alongside the new
`workflow/` subdirectory. Inspect the paths before using this option.

## Resume and background execution

```bash
bash run_batch.sh --batch study-b --results-root /path/to/results --resume --background
bash run_batch.sh --batch study-b --results-root /path/to/results --status
tail -f /path/to/results/study-b/controller.log
```

Background mode creates an independent process session with redirected input
and logs, so ordinary SSH disconnects do not stop it. Follow host policy for
persistent processes; scheduler-managed allocations may terminate all children
when the allocation ends. Foreground mode also logs to `controller.log`.

One OS advisory lock under the results root serializes batch controllers. This
prevents two batches sharing that root from independently consuming the same
CPU/memory budget. When multiple results roots share one site allocation, pass
**the same absolute `--site-lock` path at initialization for every batch**. A
second controller fails clearly rather than waiting or silently bypassing the
budget. Lock files persist, but the OS releases their locks on process exit.
Never delete lock files or use Snakemake's `--nolock` to bypass protection.

`--status` reports observed stage counts, issue Runs, signed analysis groups,
verified controller state, process-tree CPU/RSS and filesystem usage. CPU is
`ps` lifetime usage, not an instantaneous utilization sample; RSS can count
shared pages repeatedly. Unreadable/missing evidence is not counted as success.
A controller state of `FINISHED` means the scheduler exited successfully, not
that every Run or analysis group passed scientific QC. An analysis group with a plan but no observed process or terminal status is
reported `READY`; this does not assert that Snakemake currently has enough
resources to schedule it.

## Stop and retry

```bash
bash run_batch.sh --batch study-b --results-root /path/to/results --stop
bash run_batch.sh --batch study-b --results-root /path/to/results --status
bash run_batch.sh --batch study-b --results-root /path/to/results --resume --background
```

Stop verifies the stored PID, process start identity and command identity before
sending `SIGINT` to its own controller. The controller forwards it to the fresh
Snakemake process group it created. It never signals unrelated jobs or removes
locks. Wait until the controller has exited before restarting. An unidentifiable
or stale PID produces an error instead of a signal.

```bash
bash run_batch.sh --batch study-b --results-root /path/to/results \
  --retry SRR123:validate --background
bash run_batch.sh --batch study-b --results-root /path/to/results \
  --retry SRR123:pimento:SE:rc_merged --dry-run
```

Retry selects recorded `ERROR`, `PENDING` or `REVIEW` status outputs, forces only
those file targets within the full DAG to refresh downstream decisions and reports.
Supported stages are `metadata`, `download`, `convert`, `validate`, `fastqc`,
`pimento`, `qc`, and `samba`. File stages accept an optional role; PIMENTO accepts
an optional mode. A saMBA retry reruns the complete signed group containing the
Run, never a partial member list. Metadata uses the shared checkpoint, whose
cache preserves already resolved metadata. Fix the underlying issue first;
retry is not an override of QC criteria.

If a successful conversion produced corrupt FASTQs that validation quarantined,
`--retry RUN:convert` can reuse the workflow-owned, validated SRA retained for
that Run. It requires the published FASTQ cache and pending conversion directory
to be absent; verified FASTQs are never removed or replaced to enable a retry.

## Audited compatibility migration

For initialized local FASTQ batches affected by FastQC 0.13.0 rejecting
`--noextract`, follow the [migration procedure](../deploy/migration.md). It
requires stopped tasks, unchanged original sources/configuration and a separate
upgrade checkout. `plan` and `apply` do not run scientific jobs; `apply` backs up
state and sets a prepared migration ID while preserving resource settings.

```bash
bash run_batch.sh --batch study-b --results-root /path/to/results \
  --resume --migration MIGRATION_ID --dry-run
# After reviewing the native DAG:
bash run_batch.sh --batch study-b --results-root /path/to/results \
  --resume --migration MIGRATION_ID --background
```

Use the new checkout for these commands. The migration ID selects only recorded
unsupported-option failures for forced retry in the full DAG. Normal source
fingerprint and Snakemake rerun checks remain enabled. The procedure documents
backup contents, supported reuse, interrupted execution and rollback.
