"""Checks for pinned source adaptation and saMBA's output contract."""

import gzip
import hashlib
from pathlib import Path
import sys
from types import SimpleNamespace

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow" / "scripts"))
import samba
from common import read_json


def write_qc(path, first="TRUE", second="TRUE"):
    path.write_text(f"QC 1 - author check: {first}\nQC 2 - author check : {second}\n")


def write_study(path, layout):
    for part in ("logs", "outputs", "01.dada2"):
        (path / part).mkdir()
    if layout == "SE":
        (path / "01.dada2" / "SE_track_reads_through_pipeline.tsv").write_text(
            "input\tfiltered\tdenoisedF\tnochim\nSRR123\t10\t10\t9\t8\n"
        )
    else:
        (path / "01.dada2" / "track_reads_through_pipeline.tsv").write_text(
            "input\tfiltered\tdenoisedF\tdenoisedR\tmerged\tnochim\nSRR123\t10\t10\t9\t9\t9\t8\n"
        )
    (path / "outputs" / "ASV_count_table.tsv").write_text(
        "SRR123\tfull_taxonomy\tsequence\n8\tBacteria;NA\tACGT\n"
    )
    (path / "outputs" / "ASVs.fa").write_text(">ASV1_Bacteria;NA\nACGT\n")
    (path / "outputs" / "genus_count_table.tsv").write_text(
        "full_taxonomy\tSRR123\nBacteria;NA\t8\n"
    )


def test_patch_preserves_scientific_settings():
    source = f'{samba.DROP_ORIGINAL}\nfilterAndTrim(trimLeft=0, multithread=TRUE)\n#dada(multithread=TRUE)\n'
    patched = samba.patch_source(source.encode()).decode()
    assert samba.DROP_PATCHED in patched
    assert f"filterAndTrim(trimLeft=0, {samba.THREAD_PATCHED})" in patched
    assert "#dada(multithread=TRUE)" in patched
    with pytest.raises(RuntimeError, match="matrix compatibility patch"):
        samba.patch_source(patched.encode())


def test_reference_can_be_pinned_with_sha256_only(tmp_path, monkeypatch):
    code = f"{samba.FILTER_ORIGINAL}\n{samba.DROP_ORIGINAL}\ntest_call(multithread=TRUE)\n".encode()
    files = {name: code for name in samba.UPSTREAM_FILES}
    files[samba.ANALYSIS_SHELL] = samba.RERUN_ORIGINAL.encode()
    monkeypatch.setattr(samba, "source_blobs", lambda source, commit: files)
    monkeypatch.setattr(samba, "verify_runtime_versions", lambda log_path: samba.R_VERSIONS)
    reference = tmp_path / "reference.gz"
    reference.write_bytes(gzip.compress(b">Taxonomy\nACGT\n", mtime=0))
    checksum = hashlib.sha256(reference.read_bytes()).hexdigest()
    settings = {
        "source": str(tmp_path), "reference": str(reference), "commit": "a" * 40,
        "reference_sha256": checksum, "reference_md5": "",
    }
    marker = tmp_path / "assets.json"
    samba.check_assets(settings, marker, tmp_path / "samba.log")
    assert read_json(marker)["reference_sha256"] == checksum
    assert read_json(marker)["patch_revision"] == samba.PATCH_REVISION
    assert set(read_json(marker)["patched_files"]) == set(samba.UPSTREAM_FILES)
    settings["reference_sha256"] = "b" * 64
    with pytest.raises(RuntimeError, match="Reference SHA-256"):
        samba.check_assets(settings, marker, tmp_path / "samba.log")


def test_pe_fallback_tracks_se_results_and_losses(tmp_path):
    write_study(tmp_path, "SE")
    write_qc(tmp_path / "logs" / "QC_report.log", first="FALSE")
    write_qc(tmp_path / "logs" / "QC_report_rerun.log")
    status = samba.inspect_analysis(tmp_path, "PE", {"SRR123", "SRR124"}, "samba.log", 0)
    assert status["status"] == "PASS"
    assert status["effective_analysis_layout"] == "SE"
    assert [entry["run_accession"] for entry in status["sample_losses"]] == ["SRR124"]
    assert status["sample_losses"][0]["reason"] == "dada2_sample_missing_from_tracking"


def test_se_final_qc_failure_is_distinct_from_incomplete_output(tmp_path):
    write_study(tmp_path, "SE")
    report = tmp_path / "logs" / "QC_report.log"
    write_qc(report, second="FALSE")
    status = samba.inspect_analysis(tmp_path, "SE", {"SRR123"}, "samba.log", 0)
    assert status["status"] == "REVIEW"
    assert status["reason"] == "samba_project_qc_failed"
    write_qc(report)
    (tmp_path / "outputs" / "ASVs.fa").write_text(">ASV1_Bacteria;NA\nTGCA\n")
    status = samba.inspect_analysis(tmp_path, "SE", {"SRR123"}, "samba.log", 0)
    assert status["status"] == "ERROR"
    assert "sequences" in status["error_detail"]


def test_disk_reserve_defers_group_before_staging(tmp_path, monkeypatch):
    monkeypatch.setattr(samba.shutil, "disk_usage", lambda path: SimpleNamespace(free=100))
    output = tmp_path / "status.json"
    group = {
        "bioproject": "PRJNA1", "analysis_group": "PRJNA1__SE", "signature": "a" * 64,
        "layout": "SE", "members": [{"run_accession": "SRR123", "files": []}],
    }
    samba.run_analysis(group, {}, output, tmp_path / "samba.log", 2, min_free_gib=1)
    status = read_json(output)
    assert status["status"] == "PENDING"
    assert status["reason"] == "insufficient_disk_space"
    assert status["free_bytes"] == 100
    assert not list((tmp_path / "attempts").iterdir())


def test_reports_all_run_losses_when_filtering_stops_dada2(tmp_path):
    logs = tmp_path / "logs"
    logs.mkdir()
    (logs / "dada2.log").write_text("No reads passed the filter. Please revisit your filtering parameters.\n")
    status = samba.inspect_analysis(tmp_path, "SE", {"SRR123", "SRR124"}, "samba.log", 0)
    assert status["status"] == "ERROR"
    assert [item["run_accession"] for item in status["sample_losses"]] == ["SRR123", "SRR124"]
    assert {item["reason"] for item in status["sample_losses"]} == {"dada2_no_reads_passed_filter"}


def test_fallback_failure_uses_rerun_log_without_losing_first_attempt(tmp_path):
    write_study(tmp_path, "PE")
    initial = tmp_path / "logs" / "dada2.log"
    rerun = tmp_path / "logs" / "dada2_rerun.log"
    initial.write_text("PE finished but failed project QC\n")
    rerun.write_text("No reads passed the filter. Please revisit your filtering parameters.\n")
    write_qc(tmp_path / "logs" / "QC_report.log", first="FALSE")
    status = samba.inspect_analysis(tmp_path, "PE", {"SRR123"}, "samba.log", 0)
    assert status["status"] == "ERROR"
    assert status["sample_losses"][0]["log_path"] == str(rerun)
    assert initial.read_text() == "PE finished but failed project QC\n"


def test_fallback_preserves_native_outputs_and_uses_se_tracking(tmp_path):
    write_study(tmp_path, "SE")
    tracking = tmp_path / "01.dada2"
    (tracking / "track_reads_through_pipeline.tsv").write_text(
        "input\tfiltered\tdenoisedF\tdenoisedR\tmerged\tnochim\nSRR999\t10\t10\t9\t9\t9\t8\n"
    )
    native = [tracking / name for name in (
        "PE_taxonomy.rds", "PE_seqtab_nochim.rds", "environment.RData",
        "SE_taxonomy.rds", "SE_seqtab_nochim.rds", "SE_environment.RData",
    )]
    for path in native:
        path.write_bytes(b"native-output-placeholder")
    write_qc(tmp_path / "logs" / "QC_report.log", first="FALSE")
    write_qc(tmp_path / "logs" / "QC_report_rerun.log")
    status = samba.inspect_analysis(tmp_path, "PE", {"SRR123"}, "samba.log", 0)
    assert status["status"] == "PASS"
    assert status["tracking_path"].endswith("SE_track_reads_through_pipeline.tsv")
    assert all(path.read_bytes() == b"native-output-placeholder" for path in native)
