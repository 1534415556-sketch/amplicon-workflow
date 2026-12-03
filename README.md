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

A Snakemake workflow for processing publicly available 16S rRNA gene amplicon sequencing datasets, from SRA retrieval and FASTQ validation to adapter and primer screening and study-level taxonomic profiling with saMBA.

Eligible Runs proceed automatically. Adapter or primer signals and library anomalies are reported for manual review. The workflow does not perform trimming, PIMENTO AUTO, saMBA `-c`, cross-study abundance integration, or diversity analysis.

## Workflow

| Stage | Processing unit | Result |
| --- | --- | --- |
| Retrieve | Run | `prefetch` → `vdb-validate` → `fasterq-dump --split-3` → gzip |
| Validate | Run | FASTQ integrity, read counts and observed library layout |
| Screen | FASTQ; STD also by detection mode | FastQC Adapter Content and PIMENTO STD / ATP decisions |
| Analyze | BioProject × effective layout | saMBA `-a`, final QC and taxonomic profiles |

Each Run advances as its prerequisites finish. Once a BioProject's submitted Runs reach terminal pre-analysis decisions, eligible members form separate PE and SE analysis groups. Other projects proceed independently. MultiQC summarizes FastQC reports without gating analysis.

<details>
<summary><strong>View the complete Snakemake rule graph</strong></summary>

![Rule graph generated from the workflow](images/rulegraph.svg)

The graph includes dependencies resolved by a completed synthetic test. [Graph source and regeneration](images/README.md).

</details>

## Requirements

Linux, Conda or Mamba, Internet access for SRA retrieval, and sufficient storage for SRA archives, conversion scratch files and FASTQs. Separate [environment definitions](workflow/envs/) pin the software; compatible existing Conda environments can be configured per stage.

<details>
<summary><strong>Software and reference versions</strong></summary>

| Component | Version |
| --- | --- |
| Snakemake | 9.27.0 |
| SRA Toolkit | 2.11.0 |
| FastQC / OpenJDK | 0.11.8 / 11 |
| MultiQC | 1.35 |
| PIMENTO / SeqKit | 1.0.3 / 2.10.1 |
| saMBA | Commit `1105daf66e56e2b2e85f79d25231d470c6a5cf48` |
| R / DADA2 / tidyverse | 4.3.3 / 1.30.0 / 2.0.0 |
| Taxonomy reference | SILVA 138.2 SSURef NR99 to genus |

See the [configuration guide](config/README.md) for environment overrides and resource limits.

</details>

## Installation

Clone the workflow and create its controller environment:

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

Create local settings and an input table:

```bash
cp config/config.yaml config/site.local.yaml
cp config/samples.example.tsv samples.tsv
```

Replace the example rows with the intended Runs and BioProjects; they are placeholders, not a test dataset. In `config/site.local.yaml`, set `samples: samples.tsv`, the output directory, saMBA source and reference paths. Adjust the [local profile](profiles/local/config.yaml) and minimum free-space threshold for the execution host. Local settings and input data are excluded from Git.

See the [configuration guide](config/README.md) for existing environments, resource limits, validated FASTQ reuse and safe resumption.

## Input format

Use a UTF-8 tab-separated table with one row per unique Run. Archive-reported layout is optional and is stored separately from the observed FASTQ layout.

| Column | Accepted values |
| --- | --- |
| `run_accession` | `SRR`, `ERR` or `DRR` followed by digits |
| `bioproject` | INSDC BioProject accession |
| `library_layout` | `PAIRED`, `SINGLE`, or blank |

[View the example table](config/samples.example.tsv).

### Preparing a samples table from Run accessions

If only public Run accessions are available, put one `SRR`, `ERR` or `DRR` accession on each line of a text file. The optional metadata helper uses the [ENA file report API](https://ena-docs.readthedocs.io/en/latest/retrieval/programmatic-access/file-reports.html) to prepare the three-column input table:

```bash
python workflow/scripts/fetch_metadata.py \
  --input accessions.txt --output samples.tsv
```

The helper requests `run_accession`, `study_accession` and `library_layout`, validates the returned Run and BioProject, removes duplicate input entries, and records unresolved or invalid entries in `metadata_failures.tsv` beside the output table (or the path supplied with `--failures`). A nonempty successful subset is written even if some entries fail. Review and resolve failures before declaring the dataset complete. If no entry is resolved, the helper returns a nonzero exit status. The helper does not download FASTQs; an existing complete samples table can be used without running it.

## Usage

From the repository root, inspect the initial DAG:

```bash
snakemake --profile profiles/local \
  --software-deployment-method conda \
  --configfile config/site.local.yaml --dry-run
```

Run the workflow:

```bash
snakemake --profile profiles/local \
  --software-deployment-method conda \
  --configfile config/site.local.yaml
```

Snakemake adds downstream jobs as checkpoints resolve FASTQ layouts and eligible group membership. To stop at pre-analysis screening and reports, append `-- qc_reports` to the run command. See [background operation and retries](config/README.md#background-operation).

## Output files

Paths are relative to the configured output directory.

| Directory | Contents |
| --- | --- |
| `download/fastq/` | Validated compressed FASTQs and per-Run validation records |
| `fastqc/`, `pimento/` | Complete screening reports, separated by file and detection mode |
| `analysis/PROJECT__LAYOUT/SIGNATURE/` | Input manifest, native saMBA accession table, status, logs and analysis outputs |
| `reports/` | Run decisions, manual-review lists, group outcomes and MultiQC summary |

<details>
<summary><strong>Report files</strong></summary>

| File under `reports/` | Contents |
| --- | --- |
| `run_status.tsv` | Reported and observed layouts and per-Run QC decisions |
| `failures.tsv` | Combined issues with stage, role, status, reason and log path |
| `{download,fastqc,pimento,samba}_failures.tsv` | Stage-specific issues |
| `manual_review_runs.tsv` | Runs requiring manual review |
| `pimento_auto_candidates.tsv` | FASTQs with negative STD results and an ATP-positive end |
| `fastq_ready_auto.tsv` | Automatically eligible Runs and their analysis FASTQs |
| `samba_projects.tsv` | Signed group analysis outcomes |
| `samba_accessions.tsv` | Run membership across saMBA groups |
| `samba_sample_losses.tsv` | Samples lost during saMBA processing and reported reasons |
| `multiqc/` | Aggregate FastQC report and reporting status |

</details>

## Quality control and failure handling

| Check | Acceptance and handling |
| --- | --- |
| FASTQ integrity | Valid gzip streams, nonempty four-line records, matching sequence/quality lengths and mate counts. Missing mates and count mismatches require review. Intact PE mates can proceed with orphan reads recorded separately. |
| Adapters | Only FastQC **Adapter Content** determines eligibility. `PASS` means no signal reached the module's warning threshold; `WARN` or `FAIL` requires review. |
| Primers | All required STD detections and both ATP ends must be negative, with complete reports. Positive signals require review; negative STD with positive ATP is also listed as an AUTO candidate. |
| saMBA | Preserve author-defined QC and the PE-to-R1 fallback. Check final QC, ASV counts, representative sequences, genus counts and reads tracking before recording success. |

PIMENTO STD uses the default primer library at `-m 0.50`. PE mates are screened separately without `--merged`; SE reads use `--merged` in the original and a temporary reverse-complement orientation. Analysis retains the original sequence direction. The full primer-proportions report is retained; an empty selected-primer report counts as negative only after successful execution with complete required outputs. ATP predicts terminal sequence conservation, not the fraction of reads containing primers.

Reports distinguish `PASS`, `ERROR`, `REVIEW`, `PENDING` and `NOT_RUN`. Run-specific failures record the stage, reason and log path while independent work proceeds. A project with a `PENDING` Run awaits a terminal decision. Missing software and invalid configuration stop the affected tasks. [Detailed methods and status definitions](workflow/documentation.md).

## Reproducibility

Analysis manifests record Run membership, effective layout, FASTQ fingerprints, software and reference identities, and parameters. Changed group membership or inputs produce a new signature and preserve previous results. The pinned saMBA source receives documented [matrix-shape and thread-control compatibility patches](workflow/documentation.md#samba-integration).

After manual correction, analyze the reviewed and previously eligible Runs together as one complete group in a new output directory. Error learning and project QC depend on that membership; separate analyses cannot be appended as an equivalent result. [Manual analysis inputs](workflow/documentation.md#manual-analysis).

## Citation and references

Cite this repository and its exact commit using [CITATION.cff](CITATION.cff), together with the software and reference database used in the analysis.

<details>
<summary><strong>Software and method references</strong></summary>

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
