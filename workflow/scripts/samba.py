"""Run one versioned analysis group with the pinned saMBA implementation."""

import csv
from decimal import Decimal, InvalidOperation
import gzip
import hashlib
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

from common import command, read_json, record, sha256, write_json


UPSTREAM_FILES = (
    "license.md",
    "bin/samba.sh",
    "scripts/analyse_project.sh",
    "scripts/analysis/library_layout.sh",
    "scripts/analysis/PE_dada2.R",
    "scripts/analysis/SE_dada2.R",
    "scripts/analysis/project_quality_check_dada2.R",
    "scripts/analysis/collapse_asv_to_genus.R",
)
R_FILES = ("scripts/analysis/PE_dada2.R", "scripts/analysis/SE_dada2.R")
R_VERSIONS = {"R": "4.3.3", "DADA2": "1.30.0", "tidyverse": "2.0.0"}
DROP_ORIGINAL = 'out <- out[out[, "reads.out"] > 0, ]'
DROP_PATCHED = 'out <- out[out[, "reads.out"] > 0, , drop = FALSE]'
THREAD_ORIGINAL = "multithread=TRUE"
THREAD_PATCHED = 'multithread=as.integer(Sys.getenv("SAMBA_THREADS"))'
PATCHES = {
    "dada2_preserve_matrix": {"from": DROP_ORIGINAL, "to": DROP_PATCHED},
    "dada2_bound_threads": {"from": THREAD_ORIGINAL, "to": THREAD_PATCHED},
}
TRACK_FIELDS = {
    "PE": ("input", "filtered", "denoisedF", "denoisedR", "merged", "nochim"),
    "SE": ("input", "filtered", "denoisedF", "nochim"),
}
VERSION_EXPRESSION = (
    'cat(paste0("R=", getRversion(), "\\nDADA2=", packageVersion("dada2"), '
    '"\\ntidyverse=", packageVersion("tidyverse"), "\\n"))'
)
DADA2_PARAMETERS = {
    "filterAndTrim": {
        "trimLeft": 0, "trimRight": 0, "minLen": 50, "maxLen": "Inf",
        "maxN": 0, "rm.phix": True, "truncQ": 0,
    },
    "learnErrors": {"nbases": 100_000_000},
    "mergePairs": {"minOverlap": 20},
    "removeBimeraDenovo": {"method": "consensus"},
    "assignTaxonomy": {"tryRC": True},
}


def git_output(source, *args):
    try:
        return subprocess.run(
            ["git", "-C", str(source), *args], check=True, capture_output=True,
        ).stdout
    except subprocess.CalledProcessError as error:
        detail = error.stderr.decode(errors="replace").strip()
        raise RuntimeError(f"Unable to read the saMBA Git checkout at {source}: {detail}") from error


def reference_stat(reference):
    stat = reference.stat()
    return {
        "device": stat.st_dev, "inode": stat.st_ino,
        "bytes": stat.st_size, "mtime_ns": stat.st_mtime_ns, "ctime_ns": stat.st_ctime_ns,
    }


def patch_source(data):
    original = data.decode()
    if original.count(DROP_ORIGINAL) != 1:
        raise RuntimeError("The pinned saMBA source does not match the matrix compatibility patch")
    lines = original.replace(DROP_ORIGINAL, DROP_PATCHED).splitlines(keepends=True)
    active_calls = sum(line.count(THREAD_ORIGINAL) for line in lines if not line.lstrip().startswith("#"))
    if active_calls == 0:
        raise RuntimeError("The pinned saMBA source does not match the thread-limit compatibility patch")
    return "".join(
        line if line.lstrip().startswith("#") else line.replace(THREAD_ORIGINAL, THREAD_PATCHED)
        for line in lines
    ).encode()


def source_blobs(source, commit):
    head = git_output(source, "rev-parse", "HEAD").decode().strip()
    if head != commit:
        raise RuntimeError(f"saMBA checkout HEAD is {head}. Expected {commit}")
    return {name: git_output(source, "show", f"{commit}:{name}") for name in UPSTREAM_FILES}


def verify_runtime_versions(log_path):
    result = command(["Rscript", "--vanilla", "-e", VERSION_EXPRESSION], log_path, capture=True)
    versions = dict(line.split("=", 1) for line in result.stdout.splitlines() if "=" in line)
    if versions != R_VERSIONS:
        raise RuntimeError(f"saMBA environment has {versions}. Expected {R_VERSIONS}")
    return versions


def check_assets(settings, marker, log_path):
    """Validate the full reference once and record the exact runtime provenance."""
    source = Path(settings["source"]).resolve(strict=True)
    reference = Path(settings["reference"]).resolve(strict=True)
    commit = settings["commit"]
    files = source_blobs(source, commit)
    source_files = {name: hashlib.sha256(data).hexdigest() for name, data in files.items()}
    patched_files = {name: hashlib.sha256(patch_source(files[name])).hexdigest() for name in R_FILES}

    expected_md5 = settings["reference_md5"].lower()
    expected_sha256 = settings["reference_sha256"].lower()
    if not expected_md5 and not expected_sha256:
        raise RuntimeError("Configure at least one expected SILVA reference checksum")
    before = reference_stat(reference)
    ref_sha256 = hashlib.sha256()
    ref_md5 = hashlib.md5(usedforsecurity=False)
    with reference.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            ref_sha256.update(block)
            ref_md5.update(block)
    ref_sha256, ref_md5 = ref_sha256.hexdigest(), ref_md5.hexdigest()
    if expected_md5 and ref_md5 != expected_md5:
        raise RuntimeError(f"Reference MD5 is {ref_md5}. Expected {expected_md5}")
    if expected_sha256 and ref_sha256 != expected_sha256:
        raise RuntimeError(f"Reference SHA-256 is {ref_sha256}. Expected {expected_sha256}")
    with gzip.open(reference, "rb") as stream:
        if not stream.readline().startswith(b">") or not stream.readline().strip():
            raise RuntimeError("SILVA reference lacks a complete opening FASTA record")
        while stream.read(1024 * 1024):
            pass
    if before != reference_stat(reference):
        raise RuntimeError("The reference changed during validation")

    write_json(marker, {
        "source": str(source), "commit": commit, "source_files": source_files,
        "patched_files": patched_files, "patches": PATCHES, "versions": verify_runtime_versions(log_path),
        "dada2_parameters": DADA2_PARAMETERS,
        "reference": str(reference), "reference_sha256": ref_sha256, "reference_md5": ref_md5,
        "reference_stat": before, "reference_version": "SILVA 138.2 NR99 toGenus",
    })


def write_patched_source(destination, assets):
    files = source_blobs(assets["source"], assets["commit"])
    for name, data in files.items():
        if hashlib.sha256(data).hexdigest() != assets["source_files"][name]:
            raise RuntimeError(f"saMBA source {name} changed since provenance validation")
        if name in R_FILES:
            data = patch_source(data)
            if hashlib.sha256(data).hexdigest() != assets["patched_files"][name]:
                raise RuntimeError(f"Recorded saMBA patch for {name} differs from the current implementation")
        output = destination / name
        output.parent.mkdir(parents=True, exist_ok=True)
        output.write_bytes(data)


def prepare_inputs(attempt, group, assets):
    group_dir = attempt / "output" / group["analysis_group"]
    for name in ("00.rawdata", "logs", "outputs"):
        (group_dir / name).mkdir(parents=True)
    layout = group["layout"]
    suffixes = {"SE": {"SE": ".fastq.gz"}, "PE": {"R1": "_1.fastq.gz", "R2": "_2.fastq.gz"}}
    with (attempt / "accessions.tsv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["project", "srr"])
        for member in group["members"]:
            run = member["run_accession"]
            paths = {item["role"]: item["path"] for item in member["files"]}
            if set(paths) != set(suffixes[layout]):
                raise RuntimeError(f"Unexpected FASTQ roles for {run}: {sorted(paths)}")
            writer.writerow([group["analysis_group"], run])
            for role, suffix in suffixes[layout].items():
                link = group_dir / "00.rawdata" / f"{run}{suffix}"
                link.symlink_to(Path(paths[role]).resolve(strict=True))
    reference = Path(assets["reference"])
    if reference_stat(reference) != assets["reference_stat"]:
        raise RuntimeError("The reference changed after validation. Rebuild the saMBA asset record")
    (attempt / "reference.fa.gz").symlink_to(reference)
    write_json(attempt / "inputs.json", group)
    return group_dir


def verify_fastq_inputs(group):
    for member in group["members"]:
        for item in member["files"]:
            path = Path(item["path"])
            stat = path.stat()
            if (stat.st_size, stat.st_mtime_ns) != (item["bytes"], item["mtime_ns"]):
                if sha256(path) != item["sha256"]:
                    raise RuntimeError(f"FASTQ changed after validation. Revalidate {member['run_accession']}: {path}")


def read_qc(path):
    """Check the author's report for both Boolean QC flags."""
    lines = path.read_text(encoding="utf-8").splitlines()
    if len(lines) != 2:
        raise ValueError(f"Expected two QC statements in {path}")
    flags = []
    for index, line in enumerate(lines, 1):
        match = re.fullmatch(rf"QC {index} - .*:\s*(TRUE|FALSE)", line)
        if not match:
            raise ValueError(f"Could not parse QC statement {index} in {path}")
        flags.append(match[1] == "TRUE")
    return flags


def count_value(value, path):
    if value.isascii() and value.isdecimal():
        return int(value)
    try:
        number = Decimal(value)
        if number.is_finite() and 0 <= number <= 2**63 - 1 and number == number.to_integral_value():
            return int(number)
    except InvalidOperation:
        pass
    raise ValueError(f"Invalid read count {value!r} in {path}")


def read_tracking(path, layout, expected):
    observed = {}
    expected_fields = TRACK_FIELDS[layout]
    with path.open(encoding="utf-8", newline="") as stream:
        rows = csv.reader(stream, delimiter="\t")
        if tuple(next(rows, [])) != expected_fields:
            raise ValueError(f"Unexpected read-tracking header in {path}")
        for row in rows:
            if len(row) != len(expected_fields) + 1 or row[0] not in expected or row[0] in observed:
                raise ValueError(f"Unexpected read-tracking row in {path}: {row}")
            counts = dict(zip(expected_fields, (count_value(value, path) for value in row[1:])))
            valid = counts["input"] >= counts["filtered"] >= counts["denoisedF"] and counts["filtered"] > 0
            if layout == "PE":
                valid = (
                    valid and counts["filtered"] >= counts["denoisedR"]
                    and min(counts["denoisedF"], counts["denoisedR"]) >= counts["merged"] >= counts["nochim"]
                )
            else:
                valid = valid and counts["denoisedF"] >= counts["nochim"]
            if not valid:
                raise ValueError(f"Inconsistent read counts in {path}: {row}")
            observed[row[0]] = counts["nochim"]
    if not observed:
        raise ValueError(f"No samples found in {path}")
    return observed


def fasta_records(path):
    with path.open(encoding="utf-8") as stream:
        sequence = None
        for line in stream:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if sequence is not None:
                    yield "".join(sequence)
                if len(line) == 1:
                    raise ValueError(f"Empty FASTA identifier in {path}")
                sequence = []
            elif sequence is None:
                raise ValueError(f"Sequence before first FASTA identifier in {path}")
            else:
                sequence.append(line)
        if sequence is not None:
            yield "".join(sequence)


def inspect_outputs(group_dir, observed):
    outputs = group_dir / "outputs"
    asv_table = outputs / "ASV_count_table.tsv"
    asv_fasta = outputs / "ASVs.fa"
    genus_table = outputs / "genus_count_table.tsv"
    fasta = fasta_records(asv_fasta)
    with asv_table.open(encoding="utf-8", newline="") as stream:
        rows = csv.reader(stream, delimiter="\t")
        header = next(rows, [])
        samples = header[:-2]
        if header[-2:] != ["full_taxonomy", "sequence"] or set(samples) != set(observed) or len(samples) != len(observed):
            raise ValueError(f"ASV table and read tracking disagree on sample columns in {asv_table}")
        abundances = dict.fromkeys(samples, 0)
        for row in rows:
            if len(row) != len(header) or not row[-2] or not row[-1]:
                raise ValueError(f"Invalid ASV table row in {asv_table}")
            if next(fasta, None) != row[-1]:
                raise ValueError(f"The ASV sequences in {asv_table} and {asv_fasta} disagree")
            for sample, value in zip(samples, row[:-2]):
                abundances[sample] += count_value(value, asv_table)
        if next(fasta, None) is not None or sum(abundances.values()) == 0:
            raise ValueError(f"Expected matching ASV outputs with retained reads in {outputs}")
        if any(abundances[sample] > observed[sample] for sample in samples):
            raise ValueError(f"ASV table contains more reads than read tracking in {asv_table}")

    with genus_table.open(encoding="utf-8", newline="") as stream:
        rows = csv.reader(stream, delimiter="\t")
        header = next(rows, [])
        samples = header[1:]
        if header[:1] != ["full_taxonomy"] or set(samples) != set(observed) or len(samples) != len(observed):
            raise ValueError(f"Genus table and ASV table disagree on sample columns in {genus_table}")
        genus_totals = dict.fromkeys(samples, 0)
        taxonomies = set()
        for row in rows:
            if len(row) != len(header) or not row[0] or row[0] in taxonomies:
                raise ValueError(f"Invalid genus table row in {genus_table}")
            taxonomies.add(row[0])
            for sample, value in zip(samples, row[1:]):
                genus_totals[sample] += count_value(value, genus_table)
        if genus_totals != abundances:
            raise ValueError(f"Genus and ASV read totals disagree in {outputs}")
    return abundances


def sample_losses(group_dir, expected, observed, retained):
    path = group_dir / "logs" / "dada2.log"
    if not path.is_file():
        tracking_dir = group_dir / "01.dada2"
        se_tracking = tracking_dir / "SE_track_reads_through_pipeline.tsv"
        path = se_tracking if se_tracking.is_file() else tracking_dir / "track_reads_through_pipeline.tsv"
    losses = []
    for run in sorted(expected):
        if run not in observed:
            reason = "dada2_sample_missing_from_tracking"
            detail = "No reads passed the upstream filter, as indicated by omission from the completed tracking table"
        elif observed[run] == 0:
            reason = "dada2_no_nonchimeric_reads"
            detail = "The completed read-tracking table records zero nonchimeric reads"
        elif retained is not None and retained[run] == 0:
            reason = "dada2_no_taxonomically_retained_reads"
            detail = "The ASV table records zero reads after upstream organelle filtering"
        else:
            continue
        losses.append(record("samba", "REVIEW", reason, str(path), run_accession=run, error_detail=detail))
    return losses


def all_samples_failed_filter(group_dir, expected):
    path = group_dir / "logs" / "dada2.log"
    if not path.is_file():
        return []
    with path.open(encoding="utf-8", errors="replace") as stream:
        if not any("No reads passed the filter. Please revisit your filtering parameters." in line for line in stream):
            return []
    return [
        record(
            "samba", "REVIEW", "dada2_no_reads_passed_filter", path,
            error_detail="DADA2 reported that all samples failed filtering before a tracking table could be written",
            run_accession=run,
        )
        for run in sorted(expected)
    ]


def inspect_analysis(group_dir, layout, expected, log_path, returncode):
    tracking_files = {"PE": "track_reads_through_pipeline.tsv", "SE": "SE_track_reads_through_pipeline.tsv"}
    first_report = group_dir / "logs" / "QC_report.log"
    rerun_report = group_dir / "logs" / "QC_report_rerun.log"
    effective = layout
    try:
        initial = read_qc(first_report)
        if layout == "PE" and not all(initial):
            effective = "SE"
            final_report = rerun_report
            final = read_qc(final_report)
        else:
            final_report = first_report
            final = initial
        tracking_path = group_dir / "01.dada2" / tracking_files[effective]
        observed = read_tracking(tracking_path, effective, expected)
        details = {
            "initial_qc": initial, "final_qc": final, "effective_analysis_layout": effective,
            "qc_path": str(final_report), "tracking_path": str(tracking_path),
            "command_returncode": returncode, "result_dir": str(group_dir),
        }
        if not all(final):
            return record(
                "samba", "REVIEW", "samba_project_qc_failed", str(final_report),
                error_detail=f"QC1={final[0]}, QC2={final[1]}",
                sample_losses=sample_losses(group_dir, expected, observed, None), **details,
            )
        if returncode:
            raise ValueError(f"saMBA exited with status {returncode}")
        retained = inspect_outputs(group_dir, observed)
        return record(
            "samba", "PASS", "samba_completed", str(log_path),
            sample_losses=sample_losses(group_dir, expected, observed, retained), **details,
        )
    except (OSError, UnicodeError, ValueError, csv.Error) as error:
        tracking_path = group_dir / "01.dada2" / tracking_files[effective]
        try:
            observed = read_tracking(tracking_path, effective, expected)
            losses = sample_losses(group_dir, expected, observed, None)
        except (OSError, UnicodeError, ValueError, csv.Error):
            losses = all_samples_failed_filter(group_dir, expected)
        return record(
            "samba", "ERROR", "samba_incomplete_analysis", str(log_path),
            error_detail=str(error), sample_losses=losses, effective_analysis_layout=effective,
            command_returncode=returncode, result_dir=str(group_dir),
        )


def limit_cpus(args, threads, signature):
    """Apply an inherited Linux CPU affinity limit where taskset is available."""
    taskset = shutil.which("taskset")
    if taskset and hasattr(os, "sched_getaffinity"):
        available = sorted(os.sched_getaffinity(0))
        start = int(signature[:8], 16) % len(available)
        cpus = (available[start:] + available[:start])[:threads]
        return [taskset, "--cpu-list", ",".join(map(str, cpus)), *args], min(threads, len(available))
    return args, threads


def run_analysis(group, assets, output, log_path, threads, min_free_gib=0):
    verify_fastq_inputs(group)
    parent = Path(output).resolve().parent
    attempts = parent / "attempts"
    attempts.mkdir(parents=True, exist_ok=True)
    expected = {member["run_accession"] for member in group["members"]}
    identity = {name: group[name] for name in ("bioproject", "analysis_group", "layout", "signature")}

    for previous in sorted(attempts.glob("*/result.json"), key=lambda item: item.stat().st_mtime_ns, reverse=True):
        result = read_json(previous)
        if result["status"] == "PASS" and all(result.get(name) == value for name, value in identity.items()):
            existing = Path(result["result_dir"])
            verified = inspect_analysis(existing, group["layout"], expected, result["log_path"], 0)
            if verified["status"] == "PASS":
                with Path(log_path).open("a", encoding="utf-8") as stream:
                    stream.write(f"Reusing a complete saMBA analysis at {existing}\n")
                write_json(output, result)
                return

    if min_free_gib:
        free = shutil.disk_usage(attempts).free
        minimum = int(min_free_gib * 1024**3)
        if free < minimum:
            detail = f"{free} bytes free at {attempts}. At least {minimum} bytes are required"
            with Path(log_path).open("a", encoding="utf-8") as stream:
                stream.write(f"PENDING {detail}\n")
            write_json(output, record(
                "samba", "PENDING", "insufficient_disk_space", log_path,
                error_detail=detail, sample_losses=[], effective_analysis_layout="",
                result_dir="", free_bytes=free, minimum_free_bytes=minimum, **identity,
            ))
            return

    attempt = Path(tempfile.mkdtemp(prefix="attempt-", dir=attempts))
    group_dir = prepare_inputs(attempt, group, assets)
    attempt_log = attempt / "samba.log"
    # The pinned shell scripts expand their own installation path without quoting.
    # A private source directory here also keeps original checkout edits out of a run.
    with tempfile.TemporaryDirectory(prefix="samba-source-", dir="/tmp") as temp:
        source = Path(temp)
        write_patched_source(source, assets)
        args = ["bash", str(source / "bin/samba.sh"), "-i", "accessions.tsv", "-o", "output", "-r", "reference.fa.gz", "-a"]
        args, threads = limit_cpus(args, threads, group["signature"])
        environment = {
            **os.environ,
            "SAMBA_THREADS": str(threads), "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1",
            "MKL_NUM_THREADS": "1", "VECLIB_MAXIMUM_THREADS": "1", "NUMEXPR_NUM_THREADS": "1",
        }
        with attempt_log.open("w", encoding="utf-8") as stream:
            stream.write(f"SAMBA_THREADS={threads}\n")
        verify_runtime_versions(attempt_log)
        returncode = 0
        try:
            command(args, str(attempt_log), cwd=str(attempt), env=environment)
        except subprocess.CalledProcessError as error:
            returncode = error.returncode
    result = inspect_analysis(group_dir, group["layout"], expected, attempt_log, returncode)
    result.update(identity)
    result["attempt_dir"] = str(attempt)
    result["accessions_tsv"] = str(attempt / "accessions.tsv")
    result["analysis_log_path"] = str(attempt_log)
    result["analysis_threads"] = threads
    write_json(attempt / "result.json", result)
    with Path(log_path).open("a", encoding="utf-8") as stream:
        stream.write(f"{result['status']} {result['reason']} {attempt_log}\n")
    write_json(output, result)


def run_workflow_job(job):
    log_path = str(job.log[0])
    Path(log_path).parent.mkdir(parents=True, exist_ok=True)
    try:
        if job.params.operation == "assets":
            check_assets(job.params.settings, job.output[0], log_path)
        else:
            group = read_json(job.input.plan)["groups"][job.wildcards.layout]
            if group["signature"] != job.wildcards.signature:
                raise RuntimeError("The saMBA analysis signature differs from the project plan")
            run_analysis(
                group, read_json(str(job.input.software)), job.output[0], log_path, job.threads,
                job.params.min_free_gib,
            )
    except (OSError, RuntimeError, subprocess.CalledProcessError, ValueError) as error:
        with Path(log_path).open("a", encoding="utf-8") as stream:
            stream.write(f"System error: {error}\n")
        raise


if "snakemake" in globals():
    run_workflow_job(snakemake)
