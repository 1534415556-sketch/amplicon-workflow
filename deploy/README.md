# Deployment and host inventory

Deploy an immutable Git commit into a new directory. This script does not install
packages, replace an existing checkout, change running jobs, or start analysis.
An interrupted deployment directory is retained for inspection; select a new
empty destination for another attempt.

```bash
bash deploy/deploy_commit.sh REPOSITORY_URL FULL_40_CHARACTER_COMMIT /path/to/new/checkout
```

Record host, filesystem, resource and software observations before choosing a
site profile. Use the controller environment (Python 3.11+ and PyYAML). Tools
not on its `PATH` are reported as unavailable, not inferred from environment
names. Supply `--config /path/to/site.local.yaml` to probe every configured stage
through `conda run --name` or `--prefix`, without installing or modifying an
environment. YAML environment recipes are identified but not deployed. Version
probes run in a temporary directory because some tools write files even for
`--version`. These temporary probe outputs are removed.

```bash
python deploy/preflight.py --results-root /path/to/results \
  --samba-source /path/to/saMBA-pipeline --reference /path/to/reference.fa.gz \
  --hash-reference > /path/to/preflight.local.json
```

The optional `--write-profile /path/to/profile/config.yaml` requires explicit
`--cores`, `--mem-mb`, `--pre-cpu`, `--samba-slots`, `--samba-threads`,
`--download-slots`, `--conversion-slots`, `--validation-slots`, `--fastqc-slots`
and `--pimento-slots`. It exclusively creates that YAML; existing profiles are
never overwritten. `--require-available-cpus` sets a minimum observed host capacity,
while `--reserve-cores` leaves CPUs outside the workflow budget. Detected cgroup
CPU quota is included in the capacity check. Keep generated reports and site profiles outside the Git
checkout or in ignored local locations. CPU affinity and cgroup observations
must be reconciled with site policy before choosing limits; free resources do
not imply permission to consume them. `mem_mb` is a scheduler budget, not an OS
memory limit. The preflight does not prove biological correctness or execute a
real analysis.

See [batch operations](../workflow/batch-operations.md) for initialization,
background execution, monitoring, targeted retries and safe stopping.

## Input inventory

```bash
python deploy/preflight.py --results-root /path/to/results \
  --config /path/to/site.local.yaml --runs /path/to/accessions.txt \
  --fastq-dir /path/to/fastq > /path/to/preflight.local.json
```

Use `--fastq-map` instead of `--fastq-dir` for explicit mappings. Inventory uses
the workflow's file locator, limits discovery to the supplied Run list, and
reports compressed sizes, file roles, filename-derived layouts and missing or
ambiguous inputs. It does not decompress or hash FASTQs, infer matched read
counts, or issue validation completion markers. Normal workflow validation still
checks every selected FASTQ. Input and saMBA paths can also be read from the
local configuration; explicit CLI paths take precedence.
