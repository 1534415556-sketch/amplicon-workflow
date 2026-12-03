"""Test-only observer of native scheduler readiness and retained Job objects."""
import atexit
import json
import os
from pathlib import Path

import snakemake.cli
from snakemake.dag import DAG
from snakemake.jobs import Job

DAGS = []
READY = []
REPLACEMENTS = 0
original_init = DAG.init
original_replace = DAG.replace_job
original_prepare = Job.prepare


async def observed_init(self, *args, **kwargs):
    DAGS.append(self)
    return await original_init(self, *args, **kwargs)


async def observed_replace(self, *args, **kwargs):
    global REPLACEMENTS
    REPLACEMENTS += 1
    return await original_replace(self, *args, **kwargs)


def observed_prepare(self, *args, **kwargs):
    entry = {"rule": self.rule.name, "wildcards": dict(self.wildcards.items()),
             "incomplete_input_expand": bool(self.incomplete_input_expand)}
    READY.append(entry)
    if entry["incomplete_input_expand"]:
        raise AssertionError(f"Scheduler submitted an unresolved input: {entry}")
    return original_prepare(self, *args, **kwargs)


def save():
    values = []
    for dag in DAGS:
        current = set(dag.jobs)
        retained = set(dag._jobid)
        values.append({"active_jobs": len(current), "retained_job_ids": len(retained),
                       "inactive_job_ids": len(retained - current),
                       "checkpoints": sum(job.is_checkpoint for job in current),
                       "rules": sorted({job.rule.name for job in current})})
    Path(os.environ["TEST_DAG_METRICS"]).write_text(json.dumps({
        "dags": values, "ready": READY, "replacements": REPLACEMENTS,
    }, indent=2))


DAG.init = observed_init
DAG.replace_job = observed_replace
Job.prepare = observed_prepare
atexit.register(save)
snakemake.cli.main()
