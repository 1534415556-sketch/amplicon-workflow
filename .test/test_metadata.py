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


def sample(run="SRR123", project="PRJNA456", layout="PAIRED"):
    return dict(zip(metadata.COLUMNS, (run, project, layout)))


def paths(tmp_path, accessions="SRR123\nERR456\n"):
    source = tmp_path / "accessions.txt"
    source.write_text(accessions)
    return source, tmp_path / "work" / "runs.tsv", tmp_path / "reports" / "metadata_failures.tsv"


def test_complete_cache_avoids_network_and_keeps_input_order(tmp_path):
    source, output, failures = paths(tmp_path, "ERR456\nSRR123\nERR456\n")
    cache = tmp_path / "cache.tsv"
    metadata.write_tsv(cache, metadata.COLUMNS, [sample(), sample("ERR456", "PRJEB7", "SINGLE")])
    before = cache.read_bytes()

    def forbidden(run):
        pytest.fail(f"Unexpected network query for cached Run {run}")

    result = metadata.run_metadata(source, output, failures, cache=cache, lookup=forbidden)
    assert result["accessions"] == ["ERR456", "SRR123"]
    assert [row["run_accession"] for row in result["samples"]] == result["accessions"]
    assert not result["failures"]
    assert cache.read_bytes() == before


def test_partial_cache_failure_and_targeted_retry(tmp_path):
    source, output, failures = paths(tmp_path, "SRR123\nERR456\nDRR789\nbad\n")
    cache = tmp_path / "cache.tsv"
    metadata.write_tsv(cache, metadata.COLUMNS, [sample(), sample("SRR999")])
    calls = []
    log = tmp_path / "metadata.log"

    def lookup(run):
        calls.append(run)
        if run == "DRR789":
            raise TimeoutError("request timed out\nretry later")
        return sample(run)

    first = metadata.run_metadata(source, output, failures, cache=cache, log_path=log, lookup=lookup)
    assert calls == ["ERR456", "DRR789"]
    assert [row["run_accession"] for row in first["samples"]] == ["SRR123", "ERR456"]
    for item in first["failures"]:
        assert set(item) == set(metadata.FAILURES)
        assert item["status"] == "ERROR" and item["stage"] == "metadata"
        assert item["log_path"] == str(log)
        assert "\n" not in item["error_detail"]
    calls.clear()
    second = metadata.run_metadata(source, output, failures, lookup=lambda run: calls.append(run) or sample(run))
    assert calls == ["DRR789"]
    assert [item["run_accession"] for item in second["failures"]] == ["bad"]
    assert "SRR999" not in {row["run_accession"] for row in second["samples"]}


def test_interruption_preserves_success_even_after_declared_output_cleanup(tmp_path):
    source, output, failures = paths(tmp_path)

    def interrupted(run):
        if run == "ERR456":
            raise KeyboardInterrupt("simulated interruption")
        return sample(run)

    with pytest.raises(KeyboardInterrupt):
        metadata.run_metadata(source, output, failures, lookup=interrupted)
    assert output.is_file()
    output.unlink()  # Snakemake may remove incomplete outputs after an interrupted job.
    calls = []
    resumed = metadata.run_metadata(source, output, failures, lookup=lambda run: calls.append(run) or sample(run))
    assert calls == ["ERR456"]
    assert len(resumed["samples"]) == 2


@pytest.mark.parametrize("report", [
    "run_accession\tstudy_accession\tlibrary_layout\nSRR123\tPRJNA456\n",
    "run_accession\tstudy_accession\tlibrary_layout\nSRR123\tPRJNA456\tSINGLE\textra\n",
    "run_accession\tstudy_accession\tlibrary_layout\tlibrary_layout\nSRR123\tPRJNA456\tSINGLE\tPAIRED\n",
])
def test_malformed_ena_table_is_not_accepted(report):
    with pytest.raises(ValueError):
        metadata.parse_report("SRR123", report)


@pytest.mark.parametrize("study", ["SRP123", "ERP123", "DRP123", "", "PRJNA123;PRJEB456"])
def test_study_accessions_have_explicit_terminal_failures(study):
    report = f"run_accession\tstudy_accession\tlibrary_layout\nSRR123\t{study}\tPAIRED\n"
    rows, failures = metadata.prepare_metadata(["SRR123"], lambda run: metadata.parse_report(run, report))
    assert rows == []
    assert failures[0]["reason"] == "metadata_study_not_bioproject"
    assert failures[0]["bioproject"] == ""
    assert "BioProject" in failures[0]["error_detail"]


@pytest.mark.parametrize("contents", [
    "run_accession\tbioproject\nSRR123\tPRJNA1\n",
    "run_accession\tbioproject\tlibrary_layout\nSRR123\tPRJNA1\n",
    "run_accession\tbioproject\tlibrary_layout\nSRR123\tSRP1\tPAIRED\n",
    "run_accession\tbioproject\tlibrary_layout\nSRR123\tPRJNA1\tPAIRED\nSRR123\tPRJNA1\tPAIRED\n",
])
def test_invalid_cache_is_systemic_and_never_overwritten(tmp_path, contents):
    source, output, failures = paths(tmp_path)
    cache = tmp_path / "cache.tsv"
    cache.write_text(contents)
    with pytest.raises(ValueError):
        metadata.run_metadata(source, output, failures, cache=cache, lookup=lambda run: pytest.fail("Network"))
    assert cache.read_text() == contents
    assert not output.exists() and not failures.exists()


@pytest.mark.parametrize("settings", [
    {"timeout": 0}, {"timeout": float("inf")}, {"timeout": "30"},
    {"retries": 0}, {"retries": 11}, {"retries": True},
])
def test_invalid_settings_stop_before_network_or_output(tmp_path, settings):
    source, output, failures = paths(tmp_path)
    with pytest.raises(ValueError):
        metadata.run_metadata(source, output, failures, lookup=lambda run: pytest.fail("Network"), **settings)
    assert not output.exists() and not failures.exists()


@pytest.mark.parametrize("contents", ["# no runs\n", "run_accession\tbioproject\nSRR123\tPRJNA1\n"])
def test_invalid_accession_file_is_systemic(tmp_path, contents):
    source, output, failures = paths(tmp_path, contents)
    with pytest.raises(ValueError):
        metadata.run_metadata(source, output, failures)
    assert not output.exists()


@pytest.mark.parametrize("alias", ["direct", "symlink", "hardlink"])
def test_output_cannot_overwrite_external_metadata_cache(tmp_path, alias):
    import os

    source, output, failures = paths(tmp_path)
    cache = tmp_path / "cache.tsv"
    metadata.write_tsv(cache, metadata.COLUMNS, [sample()])
    original = cache.read_bytes()
    output.parent.mkdir()
    if alias == "direct":
        output = cache
    elif alias == "symlink":
        output.symlink_to(cache)
    else:
        os.link(cache, output)
    with pytest.raises(ValueError, match="distinct"):
        metadata.run_metadata(source, output, failures, cache=cache)
    assert cache.read_bytes() == original
    assert not failures.exists()


def test_conflicting_cached_metadata_is_systemic(tmp_path):
    source, output, failures = paths(tmp_path)
    cache = tmp_path / "cache.tsv"
    metadata.write_tsv(cache, metadata.COLUMNS, [sample()])
    metadata.write_tsv(output, metadata.COLUMNS, [sample(project="PRJNA999")])
    original = output.read_bytes()
    with pytest.raises(ValueError, match="Conflicting metadata"):
        metadata.run_metadata(source, output, failures, cache=cache)
    assert output.read_bytes() == original


def test_write_failure_retains_existing_cache(tmp_path, monkeypatch):
    cache = tmp_path / "runs.tsv"
    metadata.write_tsv(cache, metadata.COLUMNS, [sample()])
    original = cache.read_bytes()

    def fail_replace(self, destination):
        raise OSError("disk failure")

    monkeypatch.setattr(Path, "replace", fail_replace)
    with pytest.raises(OSError, match="disk failure"):
        metadata.write_tsv(cache, metadata.COLUMNS, [sample("ERR456")])
    assert cache.read_bytes() == original
    assert list(tmp_path.iterdir()) == [cache]


def test_retry_limits_and_timeout_propagation(monkeypatch):
    from urllib.error import HTTPError

    calls, waits = [], []

    def unavailable(url, timeout):
        calls.append((url, timeout))
        raise HTTPError(url, 503, "unavailable", {}, None)

    monkeypatch.setattr(metadata, "urlopen", unavailable)
    monkeypatch.setattr(metadata.time, "sleep", waits.append)
    with pytest.raises(HTTPError):
        metadata.lookup_run("SRR123", timeout=7, retries=2)
    assert len(calls) == 2 and all(timeout == 7 for _, timeout in calls)
    assert waits == [0.25, 1, 0.25]
    calls.clear()

    def missing(url, timeout):
        calls.append(url)
        raise HTTPError(url, 404, "missing", {}, None)

    monkeypatch.setattr(metadata, "urlopen", missing)
    with pytest.raises(HTTPError):
        metadata.lookup_run("SRR123", retries=3)
    assert len(calls) == 1


def test_workflow_entrypoint_all_failures_are_terminal_outputs(tmp_path, monkeypatch):
    import json
    from types import SimpleNamespace

    source, output, failures = paths(tmp_path, "SRR123\ninvalid\n")
    status = output.with_name("status.json")
    job = SimpleNamespace(
        input=SimpleNamespace(accessions=str(source)),
        output=SimpleNamespace(runs=str(output), failures=str(failures), status=str(status)),
        params=SimpleNamespace(settings={"cache": "", "timeout": 8, "retries": 1}),
        log=[str(tmp_path / "logs" / "metadata.log")],
    )
    calls = []

    def failed(run, **kwargs):
        calls.append((run, kwargs))
        raise URLError("offline fixture")

    monkeypatch.setattr(metadata, "lookup_run", failed)
    payload = metadata.workflow_main(job)
    assert json.loads(status.read_text()) == payload
    assert payload["samples"] == [] and len(payload["failures"]) == 2
    assert calls[0][1]["timeout"] == 8 and calls[0][1]["retries"] == 1
    assert output.read_text() == "\t".join(metadata.COLUMNS) + "\n"
    assert all(item["status"] == "ERROR" for item in payload["failures"])
    job.params.settings["unknown"] = True
    with pytest.raises(ValueError, match="Unknown metadata settings"):
        metadata.workflow_main(job)
