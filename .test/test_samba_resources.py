"""Resource ceilings, pinned compatibility patches and live group status."""

import hashlib
import os
from pathlib import Path
import subprocess
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow" / "scripts"))
import samba
from common import read_json
from test_samba import write_qc, write_study


def source_files():
    code = (
        f'{samba.FILTER_ORIGINAL}\n{samba.DROP_ORIGINAL}\n'
        'set.seed(01021997)\n'
        'fastqFs <- sort(list.files(pathFq, pattern="_1.fastq.gz"))\n'
        'out <- filterAndTrim(trimLeft=0, trimRight=0, minLen=50, maxLen=Inf,\n'
        '    maxN=0, rm.phix=TRUE, truncQ=0, multithread=TRUE)\n'
        'errF <- learnErrors(filtFs, nbases=1e8, multithread=TRUE)\n'
        'for(sam in sample.names){\n'
        '    ddF <- dada(derepF, err=errF, multithread=TRUE)\n'
        '}\n'
        'mergePairs(ddF, derepF, ddR, derepR, minOverlap=20)\n'
        'removeBimeraDenovo(seqtab, method="consensus", multithread=TRUE)\n'
        'assignTaxonomy(seqtab.nochim, ref_db, multithread=TRUE, tryRC=TRUE)\n'
    ).encode()
    files = {name: b"# Unmodified fixture\n" for name in samba.UPSTREAM_FILES}
    for name in samba.R_FILES:
        files[name] = code
    files[samba.ANALYSIS_SHELL] = (samba.RERUN_ORIGINAL + "\n").encode()
    return files


def test_resource_environment_overrides_ambient_nested_pools(monkeypatch):
    for name in (*samba.RESOURCE_POLICY["nested_parallelism"], "SAMBA_THREADS", "RCPP_PARALLEL_NUM_THREADS"):
        monkeypatch.setenv(name, "128")
    original_path = os.environ["PATH"]
    environment = samba.resource_environment(8)
    assert environment["SAMBA_THREADS"] == "8"
    assert environment["RCPP_PARALLEL_NUM_THREADS"] == "8"
    assert environment["PATH"] == original_path
    for name, expected in samba.RESOURCE_POLICY["nested_parallelism"].items():
        assert environment[name] == expected
    assert os.environ["SAMBA_THREADS"] == "128"


@pytest.mark.parametrize("threads", [0, -1, 2.5, True, "8"])
def test_invalid_thread_allocation_stops(threads):
    with pytest.raises(ValueError, match="positive integer"):
        samba.resource_environment(threads)


def test_replaced_fastq_with_preserved_size_and_mtime_is_rejected(tmp_path):
    fastq = tmp_path / "input.fastq.gz"
    fastq.write_bytes(b"original-bytes")
    metadata = samba.reference_stat(fastq)
    group = {"members": [{"run_accession": "SRR123", "files": [
        {"path": str(fastq), "sha256": hashlib.sha256(fastq.read_bytes()).hexdigest(), **metadata},
    ]}]}
    replacement = tmp_path / "replacement"
    replacement.write_bytes(b"modified-bytes")
    os.utime(replacement, ns=(metadata["mtime_ns"], metadata["mtime_ns"]))
    replacement.replace(fastq)
    assert fastq.stat().st_size == metadata["bytes"]
    assert fastq.stat().st_mtime_ns == metadata["mtime_ns"]
    with pytest.raises(RuntimeError, match="FASTQ changed after validation"):
        samba.verify_fastq_inputs(group)


def test_stat_change_with_identical_fastq_content_is_rehashed_and_accepted(tmp_path, monkeypatch):
    fastq = tmp_path / "input.fastq.gz"
    fastq.write_bytes(b"unchanged")
    metadata = samba.reference_stat(fastq)
    digest = hashlib.sha256(fastq.read_bytes()).hexdigest()
    group = {"members": [{"run_accession": "SRR123", "files": [
        {"path": str(fastq), "sha256": digest, **metadata},
    ]}]}
    calls = []
    monkeypatch.setattr(samba, "sha256", lambda path: calls.append(path) or digest)
    samba.verify_fastq_inputs(group)
    assert not calls
    os.utime(fastq, ns=(metadata["mtime_ns"] + 1000000, metadata["mtime_ns"] + 1000000))
    samba.verify_fastq_inputs(group)
    assert calls == [fastq]


def test_patches_leave_science_seed_and_sample_loop_unchanged():
    files = source_files()
    patched = samba.patched_source_files(files)
    assert b'"filtered_se"' in patched[samba.SE_FILE]
    assert b'"filtered_se"' not in patched[samba.R_FILES[0]]
    for name in samba.R_FILES:
        restored = patched[name].decode().replace(samba.THREAD_PATCHED, samba.THREAD_ORIGINAL)
        restored = restored.replace(samba.DROP_PATCHED, samba.DROP_ORIGINAL)
        if name == samba.SE_FILE:
            restored = restored.replace(samba.FILTER_PATCHED, samba.FILTER_ORIGINAL)
        assert restored.encode() == files[name]
    assert patched[samba.ANALYSIS_SHELL].decode().replace(samba.RERUN_PATCHED, samba.RERUN_ORIGINAL).encode() == files[samba.ANALYSIS_SHELL]
    for name in set(files) - {*samba.R_FILES, samba.ANALYSIS_SHELL}:
        assert files[name] == patched[name]


def test_unrecognized_patch_context_or_uncontrolled_threads_stop():
    files = source_files()
    files[samba.SE_FILE] = files[samba.SE_FILE].replace(samba.FILTER_ORIGINAL.encode(), b"changed_directory")
    with pytest.raises(RuntimeError, match="SE filtered-directory isolation"):
        samba.patched_source_files(files)
    files = source_files()
    files[samba.ANALYSIS_SHELL] = b"changed upstream launcher"
    with pytest.raises(RuntimeError, match="fallback log preservation"):
        samba.patched_source_files(files)
    with pytest.raises(RuntimeError, match="uncontrolled multithread"):
        samba.patch_source(source_files()[samba.SE_FILE] + b"another_call(multithread = TRUE)\n")


def test_every_runtime_source_hash_is_checked(tmp_path, monkeypatch):
    files = source_files()
    patched = samba.patched_source_files(files)
    assets = {
        "source": "fixture", "commit": "a" * 40,
        "patch_revision": samba.PATCH_REVISION, "resource_policy": samba.RESOURCE_POLICY,
        "source_files": {name: hashlib.sha256(data).hexdigest() for name, data in files.items()},
        "patched_files": {name: hashlib.sha256(data).hexdigest() for name, data in patched.items()},
    }
    monkeypatch.setattr(samba, "source_blobs", lambda source, commit: files)
    destination = tmp_path / "runtime"
    samba.write_patched_source(destination, assets)
    assert all((destination / name).read_bytes() == data for name, data in patched.items())
    assets["patched_files"][samba.ANALYSIS_SHELL] = "b" * 64
    with pytest.raises(RuntimeError, match="patch.*differs"):
        samba.write_patched_source(destination, assets)
    assets["patch_revision"] = samba.PATCH_REVISION - 1
    with pytest.raises(RuntimeError, match="policy changed"):
        samba.write_patched_source(destination, assets)


def test_fallback_shell_retains_separate_pe_and_se_logs(tmp_path):
    tools = tmp_path / "bin"
    tools.mkdir()
    rscript = tools / "Rscript"
    rscript.write_text('#!/bin/bash\nprintf "Executed %s\\n" "$1"\n')
    rscript.chmod(0o755)
    study = tmp_path / "study"
    (study / "logs").mkdir(parents=True)
    original = (
        '#!/bin/bash\nstudy_folder="$1"\nANALYSIS_SCRIPTS=fixture\nrefdb=fixture\n'
        'Rscript fixture/PE_dada2.R > ${study_folder}/logs/dada2.log 2>&1\n'
        + samba.RERUN_ORIGINAL + "\n"
    )
    script = tmp_path / "analyse.sh"
    script.write_bytes(samba.replace_once(
        original.encode(), samba.RERUN_ORIGINAL, samba.RERUN_PATCHED, "fallback log preservation",
    ))
    subprocess.run(["bash", "-n", str(script)], check=True)
    # The production wrapper passes relative paths inside its private attempt,
    # since the pinned upstream shell does not quote every path expansion.
    subprocess.run(["bash", str(script), "study"], cwd=tmp_path,
                   env={**os.environ, "PATH": f"{tools}:{os.environ['PATH']}"}, check=True)
    assert "PE_dada2.R" in (study / "logs/dada2.log").read_text()
    assert "SE_dada2.R" in (study / "logs/dada2_rerun.log").read_text()


@pytest.mark.parametrize("launch_error", [False, True])
def test_runtime_marker_tracks_wrapper_identity_and_finishes(tmp_path, monkeypatch, launch_error):
    output = tmp_path / "status.json"
    group = {
        "bioproject": "PRJNA1", "analysis_group": "PRJNA1__SE", "signature": "a" * 64,
        "layout": "SE", "members": [{"run_accession": "SRR123", "files": []}],
    }
    monkeypatch.setattr(samba, "write_patched_source", lambda source, assets: None)
    monkeypatch.setattr(samba, "verify_runtime_versions", lambda log: samba.R_VERSIONS)

    def prepare(attempt, group, assets):
        study = attempt / "study"
        study.mkdir()
        write_study(study, "SE")
        write_qc(study / "logs/QC_report.log")
        return study

    def launch(args, log, *, cwd, env):
        runtime = read_json(tmp_path / "runtime.json")
        assert runtime["state"] == "RUNNING"
        assert runtime["pid"] == os.getpid()
        assert runtime["process_start"] == samba.process_identity()
        assert runtime["threads"] == 8
        assert args[0] == "bash" and not any("taskset" in arg for arg in args)
        assert env["SAMBA_THREADS"] == "8"
        if launch_error:
            raise OSError("synthetic launch failure")

    monkeypatch.setattr(samba, "prepare_inputs", prepare)
    monkeypatch.setattr(samba, "command", launch)
    if launch_error:
        with pytest.raises(OSError, match="synthetic launch failure"):
            samba.run_analysis(group, {}, output, tmp_path / "samba.log", 8)
    else:
        samba.run_analysis(group, {}, output, tmp_path / "samba.log", 8)
        assert read_json(output)["analysis_threads"] == 8
    runtime = read_json(tmp_path / "runtime.json")
    assert runtime["state"] == "FINISHED"
    assert runtime["finished_at"] >= runtime["started_at"]
    assert runtime["command_returncode"] == (None if launch_error else 0)
