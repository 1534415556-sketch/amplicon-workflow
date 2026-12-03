"""Inventory indexing preserves input ownership and detects planning-time changes."""
import gzip
import os
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow/scripts"))
from local_fastq import build_inventory, validate_local


def fastq(path):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(gzip.compress(b"@read\nACGT\n+\nIIII\n", mtime=0))
    return path


def validate(tmp_path, settings, inventory, run="SRR1"):
    return validate_local(run, "PRJNA1", "PAIRED", settings, tmp_path / "output",
                          ["SRR1", "ERR2"], tmp_path / "validation.log", inventory=inventory)


def test_mate_appearing_after_inventory_is_not_silently_omitted(tmp_path):
    source = fastq(tmp_path / "raw/SRR1_1.fastq.gz")
    settings = {"fastq_dir": str(source.parent), "fastq_map": "", "pair_policy": "review"}
    inventory = build_inventory(settings, ["SRR1"])["SRR1"]
    fastq(tmp_path / "raw/SRR1_2.fastq.gz")
    result = validate(tmp_path, settings, inventory)
    assert result["status"] == "ERROR"
    assert "inventory changed after DAG planning" in result["error_detail"]


def test_map_change_after_inventory_requires_replanning(tmp_path, monkeypatch):
    source = fastq(tmp_path / "raw/reads.fastq.gz")
    mapping = tmp_path / "map.tsv"
    mapping.write_text(f"run_accession\trole\tpath\nSRR1\tSE\t{source}\n")
    settings = {"fastq_dir": "", "fastq_map": str(mapping), "pair_policy": "review"}
    inventory = build_inventory(settings, ["SRR1"])["SRR1"]
    mapping.write_text(mapping.read_text() + f"ERR2\tSE\t{source}\n")
    # A worker checks the saved map identity; it must not rebuild the global map.
    monkeypatch.setattr("local_fastq.read_map", lambda *args: (_ for _ in ()).throw(AssertionError("global map reread")))
    result = validate(tmp_path, settings, inventory)
    assert result["status"] == "ERROR"
    assert "map changed after DAG planning" in result["error_detail"]


def test_shared_physical_fastq_rejects_every_run_owner(tmp_path):
    source = fastq(tmp_path / "raw/SRR1.fastq.gz")
    os.link(source, source.with_name("ERR2.fastq.gz"))
    settings = {"fastq_dir": str(source.parent), "fastq_map": "", "pair_policy": "review"}
    inventory = build_inventory(settings, ["SRR1", "ERR2"])
    for run in ("SRR1", "ERR2"):
        assert "multiple requested Runs" in inventory[run]["error"]
        result = validate(tmp_path, settings, inventory[run], run)
        assert result["status"] == "ERROR"


def test_inventory_ownership_uses_the_same_captured_identity_as_workers(tmp_path, monkeypatch):
    import local_fastq
    source = fastq(tmp_path / "raw/SRR1.fastq.gz")
    os.link(source, source.with_name("ERR2.fastq.gz"))
    settings = {"fastq_dir":str(source.parent), "fastq_map":"", "pair_policy":"review"}
    # Separate identity() calls would race with observe_entries(); ownership
    # must instead use exactly the saved dev/inode observation for each file.
    monkeypatch.setattr(local_fastq, "identity", lambda path: (_ for _ in ()).throw(
        AssertionError("Ownership performed a second identity observation")))
    indexed = build_inventory(settings, ["SRR1", "ERR2"])
    assert all("multiple requested Runs" in item["error"] for item in indexed.values())


def test_map_rewrite_during_inventory_read_is_rejected(tmp_path, monkeypatch):
    import local_fastq
    import pytest
    source = fastq(tmp_path / "raw/reads.fastq.gz")
    mapping = tmp_path / "map.tsv"
    mapping.write_text(f"run_accession\trole\tpath\nSRR1\tSE\t{source}\n")
    original_read = local_fastq.read_map
    def changed_read(path):
        rows = original_read(path)
        mapping.write_text(mapping.read_text() + f"ERR2\tSE\t{source}\n")
        return rows
    monkeypatch.setattr(local_fastq, "read_map", changed_read)
    with pytest.raises(ValueError, match="map changed while building"):
        build_inventory({"fastq_dir":"", "fastq_map":str(mapping)}, ["SRR1", "ERR2"])
