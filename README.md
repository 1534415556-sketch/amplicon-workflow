<p align="center">
  <img src="images/banner.svg" alt="Amplicon sequencing workflow — public 16S rRNA gene datasets" width="100%">
</p>

<p align="center">
  <a href="https://github.com/1534415556-sketch/amplicon-workflow/actions/workflows/tests.yml"><img src="https://github.com/1534415556-sketch/amplicon-workflow/actions/workflows/tests.yml/badge.svg" alt="Workflow checks"></a>
  <a href="workflow/envs/controller.yaml"><img src="https://img.shields.io/badge/Snakemake-9.27.0-0f766e?style=flat-square" alt="Snakemake 9.27.0"></a>
  <a href="#requirements"><img src="https://img.shields.io/badge/Platform-Linux-475569?style=flat-square" alt="Platform: Linux"></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/License-MIT-475569?style=flat-square" alt="License: MIT"></a>
</p>

<p align="center">
  <a href="#installation">Installation</a> ·
  <a href="#usage">Usage</a> ·
  <a href="#output-files">Outputs</a> ·
  <a href="workflow/documentation.md">Methods</a> ·
  <a href="config/README.md">Configuration guide</a>
</p>

## Overview

A Snakemake workflow for publicly available 16S rRNA gene amplicon datasets. Both **SRA accession input** and **Local FASTQ input** start from a Run accession list, retrieve or reuse ENA metadata, and share FASTQ validation, adapter and primer screening, and study-level taxonomic profiling with saMBA.

Eligible Runs proceed automatically. Primer-positive FASTQs also receive PIMENTO AUTO candidate discovery for manual review; this does not change eligibility. The workflow does not perform trimming, saMBA `-c`, cross-study abundance integration, or diversity analysis.

## Workflow

| Stage | Processing unit | Result |
| --- | --- | --- |
| Resolve metadata | Run accession | Verified BioProject and archive-reported layout, with caching |
| Obtain FASTQs | Run | SRA retrieval and conversion, or read-only local file discovery |
| Validate | Run | FASTQ integrity, read counts, fingerprints and effective layout |
| Screen | FASTQ; STD also by detection mode | FastQC Adapter Content and PIMENTO STD / ATP decisions |
| Discover candidate primers | Primer-positive FASTQ | PIMENTO AUTO results for manual review |
| Analyze | BioProject × effective layout | saMBA `-a`, final QC and taxonomic profiles |

Runs are grouped by BioProject and effective sequencing layout (PE or SE). Once a project's submitted Runs reach terminal pre-analysis decisions, its eligible groups advance independently of other projects. PIMENTO AUTO and MultiQC contribute reports without gating analysis.

<details>
<summary><strong>View the SRA input rule graph</strong></summary>

![SRA input: native Snakemake rule graph](images/rulegraph.svg)

The graph includes dependencies resolved by completed synthetic tests. [Graph source and regeneration](images/README.md).

</details>

<details>
<summary><strong>View the Local FASTQ input rule graph</strong></summary>

![Local FASTQ input: native Snakemake rule graph](images/rulegraph-local.svg)

Local input shares metadata and downstream rules while omitting SRA retrieval and conversion. [Graph source and regeneration](images/README.md).

</details>

## Requirements

Linux, Conda or Mamba, and the Python 3.12 Snakemake environment. Stage environment recipes pin Python 3.11; an existing saMBA environment may retain Python 3.10. Network access is needed for uncached ENA metadata and SRA retrieval. Reserve storage for outputs and, in SRA mode, archives and conversion scratch files. Separate [environment definitions](workflow/envs/) pin the software; compatible existing Conda environments can be configured per stage.

<details>
<summary><strong>Software and reference versions</strong></summary>

| Component | Version |
| --- | --- |
| Snakemake | 9.27.0 |
| SRA Toolkit | 2.11.0 |
| FastQC / OpenJDK | 0.13.0 / 11 |
| MultiQC | 1.35 |
| PIMENTO / SeqKit | 1.0.3 / 2.14.0 |
| saMBA | Commit `1105daf66e56e2b2e85f79d25231d470c6a5cf48` |
| R / DADA2 / tidyverse | 4.3.3 / 1.30.0 / 2.0.0 |
| Taxonomy reference | SILVA 138.2 SSURef NR99 to genus |

See the [configuration guide](config/README.md) for environment overrides and resource limits.

</details>

## Installation

Clone the workflow and create its Snakemake environment:

```bash
git clone https://github.com/1534415556-sketch/amplicon-workflow.git
cd amplicon-workflow
conda env create -n amplicon-controller --file workflow/envs/controller.yaml
conda activate amplicon-controller
```

Obtain the fixed external saMBA source:

```bash
mkdir -p resources
git clone https://github.com/Benjamin-Valderrama/saMBA-pipeline.git \
  resources/saMBA-pipeline
git -C resources/saMBA-pipeline checkout --detach \
  1105daf66e56e2b2e85f79d25231d470c6a5cf48
```

Place the complete DADA2-formatted `silva_nr99_v138.2_toGenus_trainset.fa.gz` in `resources/`. The [SILVA 138.2 training-file release](https://zenodo.org/records/14169026) lists MD5 `1764e2a36b4500ccb1c7d5261948a414` for this file.

## Configuration

Copy the configuration template and prepare an accession list:

```bash
cp config/config.yaml config/site.local.yaml
cp config/accessions.example.txt accessions.txt
```

Replace the placeholder accessions with the intended Runs. Set the saMBA source, reference and compatible stage environments in `config/site.local.yaml`. Set `input.accessions`, `input.mode`, `output_dir` and any local FASTQ paths explicitly. Choose a resource profile and minimum free-space threshold appropriate for the host. Keep configuration and analysis inputs under version control or retain copies with the results; local paths and data do not belong in the public repository.

See the [configuration guide](config/README.md) for both input modes, local file maps, metadata caching, pairing policies and resource budgets.

## Input format

Both input modes require a UTF-8 list containing one `SRR`, `ERR` or `DRR` accession per line. A `run_accession` header and comment lines beginning with `#` are optional; repeated entries are deduplicated.

| Mode | Required inputs |
| --- | --- |
| **SRA accession input** (`sra`) | Run accession list |
| **Local FASTQ input** (`fastq`) | Run accession list and either a FASTQ directory or an explicit file map |

Local FASTQs may be stored together or in Run-named subdirectories. A [file map](config/README.md#local-fastq-input) assigns `run_accession`, `role` and `path`; roles are `SE`, `R1`, `R2` and `ORPHAN`. Files are validated in place without requiring previous workflow status files. Only listed Runs are included; missing local files are reported without downloading replacements.

Metadata is resolved automatically through the ENA file report API. A complete matching `runs.tsv` cache avoids network queries; partial caches limit queries to missing Runs. Metadata caching is shared by both modes, not a separate input mode.

## Usage

From the checkout, resolve metadata with an ordinary Snakemake target, then inspect the full analysis DAG:

```bash
snakemake prepare_metadata --snakefile workflow/Snakefile \
  --profile profiles/local --configfile config/site.local.yaml \
  --software-deployment-method conda
snakemake all --snakefile workflow/Snakefile \
  --profile profiles/local --configfile config/site.local.yaml \
  --software-deployment-method conda --dry-run
```

The first command reuses a complete metadata cache. It does not download FASTQs or run analysis. Both input modes use these commands; select `sra` or `fastq` in the configuration. For local input, set either `input.fastq_dir` or `input.fastq_map`.

Run or resume with the same working directory, configuration and profile:

```bash
snakemake all --snakefile workflow/Snakefile \
  --profile profiles/local --configfile config/site.local.yaml \
  --software-deployment-method conda --rerun-incomplete
```

Completed outputs are reused according to native Snakemake dependency and provenance checks. After changing the accession list or metadata cache, run `prepare_metadata` again before starting the full DAG. Project membership remains dynamic at the project planning stage; pre-analysis tasks use ordinary rules and record inapplicable or blocked screens as `NOT_RUN`.

See [configuration and operations](config/README.md#running-and-retrying) for background execution, safe stopping and targeted retries. Existing analyses must keep their original `--directory`, `output_dir`, configuration and profile paths, including the existing `.snakemake` directory. There is no separate batch controller or migration ID.

## Output files

Paths are relative to the configured output directory.

| Directory | Contents |
| --- | --- |
| `work/metadata/` | Resolved `runs.tsv`, metadata status and successful-query cache |
| `download/fastq/` | Validated compressed FASTQs produced in SRA mode; local inputs remain at their original paths |
| `fastqc/`, `pimento/` | Complete screening reports, separated by file and detection mode |
| `analysis/PROJECT__LAYOUT/SIGNATURE/` | Input manifest, native saMBA accession table, status, logs and analysis outputs |
| `reports/` | Run decisions, manual-review lists, group outcomes and MultiQC summary |

<details>
<summary><strong>Report files</strong></summary>

| File under `reports/` | Contents |
| --- | --- |
| `run_status.tsv` | Reported, observed and effective layouts and per-Run QC decisions |
| `metadata_failures.tsv` | Unresolved or invalid accession metadata |
| `failures.tsv` | Combined issues with stage, role, status, reason and log path |
| `{download,fastqc,pimento,samba}_failures.tsv` | Stage-specific issues |
| `manual_review_runs.tsv` | Runs requiring manual review, with per-role AUTO details in the JSON-valued `auto_details` column |
| `pimento_auto_candidates.tsv` | The narrower triage list with all required STD results negative and an ATP-positive end |
| `pimento_auto_results.tsv` | Per-file AUTO status, candidate sequences, terminal base-conservation evidence and full report paths |
| `fastq_ready_auto.tsv` | Automatically eligible Runs and their analysis FASTQs |
| `samba_projects.tsv` | Signed group analysis outcomes |
| `samba_accessions.tsv` | Run membership across saMBA groups |
| `samba_sample_losses.tsv` | Samples lost during saMBA processing and reported reasons |
| `multiqc/` | Aggregate FastQC report and reporting status |

</details>

## Quality control and failure handling

| Check | Acceptance and handling |
| --- | --- |
| FASTQ integrity | Valid gzip streams and nonempty four-line records; matching sequence/quality lengths and PE read counts. Store SHA-256 fingerprints. Pairing anomalies require review by default; optional `r1_as_se` accepts independently valid R1 for specified anomalies. |
| Adapters | Only FastQC **Adapter Content** determines eligibility. `PASS` means no signal reached the module's warning threshold; `WARN` or `FAIL` requires review. |
| Primers | Required STD detections and both ATP ends must be negative, with complete reports. Positive signals require review and trigger AUTO candidate discovery for that file; AUTO never changes the QC decision. |
| saMBA | Preserve author-defined QC and the whole-group PE-to-R1 fallback. Check final QC, ASV counts, representative sequences, genus counts and reads tracking before recording success. |

PIMENTO STD uses the default library at `-m 0.50 -t 2`. PE mates and diagnostic orphans are screened without `--merged`. SE and R1-as-SE use `--merged` in the original and temporary reverse-complement orientations; analysis retains the original sequence direction. ATP predicts terminal conservation, not the fraction of reads containing primers. Full primer-proportion reports are retained; empty selected-primer reports require successful execution and complete outputs to count as negative.

PIMENTO AUTO runs once on the original FASTQ when any required STD detection or either ATP end is positive. It uses `pimento auto -i input.fastq.gz -o result -st FR`, retains full outputs and proposes candidate sequences for manual inspection. It reports terminal conservation rather than the fraction of reads matching a primer. It does not trim reads or override `REVIEW`/`ERROR`; an AUTO execution failure is reported separately. The existing STD-negative/ATP-positive candidate list remains available alongside the broader AUTO results table.

Reports distinguish `PASS`, `ERROR`, `REVIEW`, `PENDING` and `NOT_RUN`. Run-specific metadata or FASTQ failures reach a terminal decision while independent work proceeds. A genuinely pending Run keeps its project waiting. Missing software and invalid configuration stop affected tasks. Skipped screens are never treated as negative. [Detailed methods and status definitions](workflow/documentation.md).

## Reproducibility

Analysis manifests record Run membership, reported and effective layouts, original file roles, FASTQ fingerprints, software and reference identities, and parameters. Changed group inputs or methods produce a new signature and preserve previous results. The pinned saMBA source receives documented [compatibility and resource-control patches](workflow/documentation.md#samba-integration).

The workflow separates PE and SE groups within each BioProject, whereas upstream saMBA identifies layout across its supplied project. One Run's pre-analysis pairing anomaly therefore does not downgrade intact PE Runs. Check whether a BioProject contains different amplicon regions or sequencing protocols before analyzing its members together; the workflow does not infer region compatibility.

After manual correction, analyze reviewed and previously eligible Runs together as a complete group in a separate analysis output directory. Error learning and project QC depend on membership; independent batch results cannot be appended as an equivalent analysis. [Manual analysis inputs](workflow/documentation.md#manual-analysis).

## Citation and references

Cite this repository and its exact commit using [CITATION.cff](CITATION.cff), together with the software and reference database used in the analysis.

<details>
<summary><strong>Software and method references</strong></summary>

- [ENA file report API](https://ena-docs.readthedocs.io/en/latest/retrieval/programmatic-access/file-reports.html)
- [NCBI SRA Toolkit](https://github.com/ncbi/sra-tools)
- [FastQC, Simon Andrews and Babraham Bioinformatics](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/)
- [MultiQC, Ewels et al.](https://doi.org/10.1093/bioinformatics/btw354)
- [PIMENTO](https://doi.org/10.1093/gigascience/giag083)
- [SeqKit 2](https://doi.org/10.1002/imt2.191)
- [saMBA, Valderrama et al.](https://doi.org/10.1038/s41467-025-62601-4)
- [DADA2, Callahan et al.](https://doi.org/10.1038/nmeth.3869)
- [SILVA, Quast et al.](https://doi.org/10.1093/nar/gks1219) and [DADA2-formatted training data](https://zenodo.org/records/14169026)
- [Snakemake, Mölder et al.](https://doi.org/10.12688/f1000research.29032.3)

Engineering structure follows the Snakemake template and draws on dadasnake and NanoASV. [Design references](workflow/documentation.md#design).

</details>

## License

The workflow is distributed under the [MIT License](LICENSE). saMBA remains an external dependency under its own [MIT license](https://github.com/Benjamin-Valderrama/saMBA-pipeline/blob/1105daf66e56e2b2e85f79d25231d470c6a5cf48/license.md).
