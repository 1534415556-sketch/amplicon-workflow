"""Read-only preflight probes and optional profile capacity checks."""
import importlib.util
from pathlib import Path
import sys

import pytest

REPO = Path(__file__).resolve().parents[1]

def test_preflight_requires_observed_capacity(tmp_path, monkeypatch):
    spec = importlib.util.spec_from_file_location("preflight", REPO / "deploy/preflight.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    monkeypatch.setattr(module, "command", lambda argv, **kwargs: {"command": argv, "available": False})
    monkeypatch.setattr(module.os, "cpu_count", lambda: 8)
    monkeypatch.setattr(module.os, "sched_getaffinity", lambda pid: set(range(8)), raising=False)
    profile = tmp_path / "site/config.yaml"
    argv = ["preflight", "--results-root", str(tmp_path), "--write-profile", str(profile), "--cores", "4", "--mem-mb", "4000", "--pre-cpu", "2", "--samba-slots", "1", "--samba-threads", "2", "--download-slots", "1", "--conversion-slots", "1", "--validation-slots", "1", "--fastqc-slots", "1", "--pimento-slots", "1", "--require-available-cpus", "128"]
    monkeypatch.setattr(sys, "argv", argv)
    with pytest.raises(SystemExit):
        module.main()
    assert not profile.exists()

def load_preflight():
    spec = importlib.util.spec_from_file_location("preflight_test", REPO / "deploy/preflight.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module

def test_preflight_version_probes_are_isolated_and_use_existing_envs(tmp_path, monkeypatch):
    module = load_preflight()
    calls = []
    def probe(argv, cwd=None):
        calls.append((argv, cwd))
        (Path(cwd) / "all_standard_primer_proportions.txt").write_text("probe artifact")
        return {"command": argv, "returncode": 0, "output": "fixture version"}
    monkeypatch.setattr(module, "command", probe)
    result = module.environment_versions({"pimento": "primer-env", "fastqc": str(tmp_path / "env"), "samba": "software.yaml"}, tmp_path)
    assert result["pimento"]["versions"]["pimento"]["command"][:5] == ["conda", "run", "--no-capture-output", "--name", "primer-env"]
    assert "--prefix" in result["fastqc"]["versions"]["fastqc"]["command"]
    assert not result["samba"]["observed"]
    assert calls and all(not Path(cwd).exists() for _, cwd in calls)
    assert not (tmp_path / "all_standard_primer_proportions.txt").exists()

def test_preflight_filename_inventory_does_not_parse_fastq(tmp_path):
    module = load_preflight()
    runs = tmp_path / "accessions.txt"
    runs.write_text("SRR1\nSRR2\nERR3\nDRR4\nSRR1\n")
    reads = tmp_path / "fastq"
    reads.mkdir()
    for name in ("SRR1_1.fastq.gz", "SRR1_2.fastq.gz", "SRR1.fastq.gz", "SRR2_1.fastq.gz", "ERR3.fastq.gz", "SRR999.fastq.gz"):
        (reads / name).write_bytes(b"not-a-valid-gzip")
    result = module.inventory(runs, reads)
    assert result["unique_runs"] == 4
    assert result["fastq_files"] == 5
    assert result["filename_layout_counts"] == {"PE_WITH_ORPHAN": 1, "R1_ONLY": 1, "SE": 1}
    assert result["missing_or_ambiguous"][0]["run_accession"] == "DRR4"
    assert all(path.read_bytes() == b"not-a-valid-gzip" for path in reads.iterdir())
