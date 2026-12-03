# FastQC compatibility migration

This migration repairs initialized **local FASTQ** batches affected by FastQC
0.13.0 rejecting `--noextract`, and adopts equivalent SHA-256 hashing for an
existing Python 3.10 saMBA environment. It preserves the input list, local
configuration, resource profile and original FASTQs. It does not download data,
install software or start analysis during `plan` or `apply`.

The tool supports Linux, local execution and the file persistence backend of
Snakemake 9.27.0. It requires the original clean Git checkout and its recorded
commit/source fingerprint, an unchanged batch configuration, and a separate
clean upgrade checkout. Unknown source differences are rejected. This is a
specific compatibility migration, not a general override of batch provenance.

## Stop and preserve the old checkout

Set the actual paths and the tested full upgrade commit:

```bash
OLD_REPO=/path/to/current-checkout
NEW_REPO=/path/to/new-upgrade-checkout
RESULTS_ROOT=/path/to/results
BATCH_NAME=study-a
BATCH_DIR="$RESULTS_ROOT/$BATCH_NAME"
REVISION=FULL_40_CHARACTER_TESTED_COMMIT

bash "$OLD_REPO/run_batch.sh" --batch "$BATCH_NAME" \
  --results-root "$RESULTS_ROOT" --status
# If the verified controller is running, request a graceful stop:
bash "$OLD_REPO/run_batch.sh" --batch "$BATCH_NAME" \
  --results-root "$RESULTS_ROOT" --stop
bash "$OLD_REPO/run_batch.sh" --batch "$BATCH_NAME" \
  --results-root "$RESULTS_ROOT" --status
```

Wait for the controller and its tasks to exit. `plan` and `apply` also inspect
same-user Linux process commands and working directories, obtain the recorded
site and batch locks, and require an empty native Snakemake lock directory.
They refuse to proceed when stopped state cannot be established. They do not
terminate processes or remove pre-existing locks. Avoid leaving another shell
or monitoring process with its working directory inside either checkout or the
batch workflow directory during migration checks.

Preserve the old checkout's contents and source timestamps for rollback and
for verification of existing Snakemake rerun conditions. **Do not pull, edit or
check out another revision in it.** Deploy the tested commit into a new path:

```bash
bash "$OLD_REPO/deploy/deploy_commit.sh" \
  https://github.com/1534415556-sketch/amplicon-workflow.git \
  "$REVISION" "$NEW_REPO"
```

Use the existing controller environment for the following Python commands.
Verify the installed stage versions with [preflight.py](README.md), especially
FastQC 0.13.0 and any named/prefix environment overrides. The migration itself
checks `fastqc --version` in the configured existing FastQC environment (or on
PATH when Conda deployment is disabled). For a YAML-managed environment, it
checks the pinned recipe and leaves deployment to Snakemake. The migration does
not install or upgrade environments. A changed default recipe can cause Conda
rerun triggers; it cannot be treated as equivalent merely because its intended
software version matches a report.

## Inspect and apply

```bash
python "$NEW_REPO/deploy/migrate_batch.py" plan --batch-dir "$BATCH_DIR" \
  > "$BATCH_DIR/migration-plan.json"
```

The default `--new-repo` is the checkout containing the migration script; it can
also be supplied explicitly. Inspect the plan's old/new commits, source and
configuration fingerprints, source-change reasons, resource profile and selected
FastQC targets. Only `ERROR` records whose corresponding log contains a verified
unsupported `noextract` option diagnostic are selected. Merely finding the
option in a recorded command is insufficient. Retained completed FastQC results
must identify version 0.13.0; older or unversioned results are not silently
accepted. Other errors remain ordinary recorded failures.

The plan seeks to reuse completed metadata, FASTQ validation and saMBA asset
checks. It rejects changes outside the reviewed compatibility patch and refuses
to suppress a pre-existing shared-script rerun. If an environment or source
change makes reuse unverifiable, investigate the reported reason; do not delete
provenance records to make the plan pass.

```bash
python "$NEW_REPO/deploy/migrate_batch.py" apply --batch-dir "$BATCH_DIR" \
  > "$BATCH_DIR/migration-apply.json"
MIGRATION_ID=$(python -c 'import json,sys; print(json.load(open(sys.argv[1]))["migration_id"])' \
  "$BATCH_DIR/migration-apply.json")
```

`apply` obtains the same locks and repeats validation. It creates an immutable
backup and audit under `BATCH/migrations/ID/`, recording original and replacement
manifests, both commits/source fingerprints, exact changes, selected failures,
backup hashes and source timestamps. It snapshots workflow status/report state, all workflow logs, selected FastQC
reports, small analysis status/runtime records and native Snakemake metadata. Configuration and
resource profile bytes remain unchanged, including the existing core budget and
saMBA concurrency/thread allocation.

The batch manifest then points to the new checkout and source fingerprint with
migration phase `prepared`. No scientific task has run at this point. Ordinary
resume remains blocked until this migration ID is explicitly supplied.

## Review the native dry-run and resume

```bash
bash "$NEW_REPO/run_batch.sh" --batch "$BATCH_NAME" \
  --results-root "$RESULTS_ROOT" --resume --migration "$MIGRATION_ID" --dry-run
tail -n 160 "$BATCH_DIR/controller.log"
```

The launcher forces selected failures within the full native DAG, so their file
and Run QC decisions, project plans and reports refresh in the same invocation.
Missing tasks can also run normally. Check that already completed metadata,
validation, PIMENTO or saMBA asset jobs are not scheduled solely because of the
compatibility update. Checkpoint-dependent tasks become known as upstream
results are produced; the initial dry-run cannot show every future job.

For this narrowly verified patch, `apply` records and copies old source mtimes
to corresponding scripts in the dedicated new checkout. It does not touch result
timestamps or alter Snakemake metadata. Exact Git/source comparisons and the
normal batch fingerprint guard remain in place. Each migrated invocation uses a
fresh runtime source cache so restored source mtimes cannot select stale script
contents. Native code, environment, input and parameter rerun checks remain
enabled: do not use `--cleanup-metadata`, `--nolock`, output `touch` commands or a
global `--rerun-triggers mtime` workaround.

After approving the dry-run, resume explicitly:

```bash
bash "$NEW_REPO/run_batch.sh" --batch "$BATCH_NAME" \
  --results-root "$RESULTS_ROOT" --resume --migration "$MIGRATION_ID" --background
bash "$NEW_REPO/run_batch.sh" --batch "$BATCH_NAME" \
  --results-root "$RESULTS_ROOT" --status
```

A successful scheduler run records phase `attempted`; this denotes execution,
not scientific QC success. New `ERROR` or `REVIEW` results remain visible.
Interrupted migration runs can be resumed with the same ID; unchanged original
failures or missing targets are forced again, while completed repairs are reused.
Use normal [targeted retries](../workflow/batch-operations.md#stop-and-retry) for
new failures after investigating their causes.

## Roll back

Stop the migrated controller through the new checkout, wait for all tasks to
exit, then run:

```bash
bash "$NEW_REPO/run_batch.sh" --batch "$BATCH_NAME" \
  --results-root "$RESULTS_ROOT" --stop
python "$NEW_REPO/deploy/migrate_batch.py" rollback \
  --batch-dir "$BATCH_DIR" --migration-id "$MIGRATION_ID"
```

Rollback rechecks process/lock state, both source identities, configuration,
audit and backup fingerprints. It archives current state before restoring the
backed-up workflow state, reports, logs, selected FastQC artifacts, small
analysis status/runtime records and native metadata. New analysis status/runtime
records are archived; signed analysis directories and large native analysis
files are retained. Raw FASTQs are never changed. Rollback sets a `rolling_back`
gate before restoring state and restores the original manifest last. If interrupted,
resume remains blocked; repeat the same rollback command to finish restoration. Inspect the rollback record and archived
state before restarting the old workflow. The old unsupported option can still
fail under FastQC 0.13.0 after rollback; rollback restores provenance and state,
it does not make the old command compatible.

Keep both checkouts, the audit and its backup intact while rollback is needed.
Use a fresh dedicated upgrade checkout for another migration attempt.
