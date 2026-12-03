"""Offline tests for ENA metadata input preparation."""

import csv
import sys
from pathlib import Path
from urllib.error import URLError

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow" / "scripts"))
import fetch_metadata as metadata


def test_accession_list(tmp_path):
    path = tmp_path / "accessions.txt"
    path.write_text("run_accession\nSRR123\n\nERR456\nSRR123\n# comment\nDRR789\n")
    assert metadata.read_accessions(path) == ["SRR123", "ERR456", "DRR789"]


def test_parse_report():
    report = "run_accession\tstudy_accession\tlibrary_layout\nSRR123\tPRJNA456\tPAIRED\n"
    assert metadata.parse_report("SRR123", report) == {
        "run_accession": "SRR123", "bioproject": "PRJNA456", "library_layout": "PAIRED"
    }
    for invalid in (report.replace("SRR123", "SRR999"),
                    report.replace("PRJNA456", "SRP456"),
                    report.replace("PAIRED", "INVALID"),
                    report + "SRR123\tPRJNA456\tPAIRED\n",
                    report.splitlines()[0] + "\n"):
        with pytest.raises(ValueError):
            metadata.parse_report("SRR123", invalid)


def test_lookup_and_partial_failure(tmp_path, monkeypatch):
    report = b"run_accession\tstudy_accession\tlibrary_layout\nSRR123\tPRJNA456\tPAIRED\n"

    class Response:
        def __enter__(self):
            return self

        def __exit__(self, *args):
            pass

        def read(self):
            return report

    def open_url(url, timeout):
        assert timeout == 30
        assert "result=read_run" in url
        assert "fields=run_accession%2Cstudy_accession%2Clibrary_layout" in url
        if "accession=ERR456" in url:
            raise URLError("test network error")
        assert "accession=SRR123" in url
        return Response()

    monkeypatch.setattr(metadata, "urlopen", open_url)
    monkeypatch.setattr(metadata.time, "sleep", lambda _: None)
    source = tmp_path / "accessions.txt"
    output = tmp_path / "runs.tsv"
    source.write_text("SRR123\nERR456\ninvalid\nSRR123\n")
    assert metadata.main(["--input", str(source), "--output", str(output)]) == 0
    with output.open() as handle:
        assert list(csv.DictReader(handle, delimiter="\t")) == [
            {"run_accession": "SRR123", "bioproject": "PRJNA456", "library_layout": "PAIRED"}
        ]
    with (tmp_path / "metadata_failures.tsv").open() as handle:
        failures = list(csv.DictReader(handle, delimiter="\t"))
    assert [(row["run_accession"], row["reason"]) for row in failures] == [
        ("ERR456", "metadata_lookup_failed"), ("invalid", "invalid_accession")
    ]
