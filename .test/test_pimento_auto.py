"""PIMENTO 1.0.3 AUTO is a per-file diagnostic and never changes screening QC."""

import copy
import gzip
import json
from pathlib import Path
import subprocess
import sys
from types import SimpleNamespace

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow" / "scripts"))
import pimento_auto
from download import file_metadata
from screen import STD_MAX_PROPORTION


REPORTS = ("bcv.tsv", "cutoffs.tsv", "chosen_cutoffs.txt", "auto_primers.fasta")


def auto_reports(directory, strands=("F", "R"), conservation=1.0):
    directory.mkdir(parents=True, exist_ok=True)
    (directory / "result_bcv.tsv").write_text(
        "\t" + "\t".join(map(str, range(2, 25))) + "\n"
        + "".join(strand + "\t" + "\t".join([str(conservation)] * 23) + "\n" for strand in ("F", "R")))
    (directory / "result_cutoffs.tsv").write_text(
        "strand\tinf_point\n" + "".join(f"{strand}\t10\n{strand}\t20\n" for strand in strands))
    (directory / "result_chosen_cutoffs.txt").write_text("".join(f"{strand}: 15\n" for strand in strands))
    # The author does not equate inferred sequence length with the chosen cutoff.
    (directory / "result_auto_primers.fasta").write_text("".join(
        f">{strand}_auto\n{'ACGTRYSWKMBDHVNN' if strand == 'F' else 'CCGT'}\n" for strand in strands))


@pytest.mark.parametrize("strands", [("F",), ("R",), ("F", "R")])
@pytest.mark.parametrize("conservation", [0.25, 1.0, STD_MAX_PROPORTION])
def test_native_one_or_two_end_predictions_preserve_semantics(tmp_path, strands, conservation):
    auto_reports(tmp_path, strands, conservation)
    result = pimento_auto.parse_auto(tmp_path)
    assert [item["strand"] for item in result["candidates"]] == list(strands)
    assert [item["read_end"] for item in result["candidates"]] == ["5p" if s == "F" else "3p" for s in strands]
    assert all(item["cutoff"] == 15 and len(item["sequence"]) != 15 for item in result["candidates"])
    assert result["base_conservation"] == {strand: [conservation] * 23 for strand in ("F", "R")}
    assert result["read_match_proportion"] is None
    assert result["proportion_type"] == "window_mean_base_conservation"
    assert [item["orientation"] for item in result["candidates"]] == [
        "original_read" if strand == "F" else "reverse_complement_end_consensus" for strand in strands]


@pytest.mark.parametrize("suffix", REPORTS)
@pytest.mark.parametrize("damage", ["missing", "empty"])
def test_missing_or_empty_reports_never_mean_negative(tmp_path, suffix, damage):
    auto_reports(tmp_path)
    path = tmp_path / f"result_{suffix}"
    path.unlink() if damage == "missing" else path.write_text("")
    with pytest.raises(ValueError, match="Missing or empty"):
        pimento_auto.parse_auto(tmp_path)


@pytest.mark.parametrize("suffix,old,new", [
    ("bcv.tsv", "\t2\t3", "position\t2\t3"),
    ("bcv.tsv", "\nR\t", "\nF\t"),
    ("bcv.tsv", "\nR\t", "\nX\t"),
    ("bcv.tsv", "\t1.0", "\tnan"),
    ("bcv.tsv", "\t1.0", "\tinf"),
    ("bcv.tsv", "\t1.0", "\t-0.1"),
    ("bcv.tsv", "\t1.0", "\t1.01"),
    ("cutoffs.tsv", "strand\tinf_point", "strand\tposition"),
    ("cutoffs.tsv", "F\t10", "X\t10"),
    ("cutoffs.tsv", "F\t10", "F\tten"),
    ("cutoffs.tsv", "F\t10", "F\t9"),
    ("cutoffs.tsv", "F\t20", "F\t21"),
    ("cutoffs.tsv", "F\t20", "F\t10"),
    ("chosen_cutoffs.txt", "F: 15", "F: 16"),
    ("chosen_cutoffs.txt", "F: 15", "F: 15\nF: 15"),
    ("chosen_cutoffs.txt", "F: 15", "F\t15"),
    ("chosen_cutoffs.txt", "R: 15\n", ""),
    ("auto_primers.fasta", ">F_auto", ">F_other"),
    ("auto_primers.fasta", ">R_auto", ">F_auto"),
    ("auto_primers.fasta", "CCGT", "ACGT-"),
    ("auto_primers.fasta", "CCGT", ""),
    ("auto_primers.fasta", ">R_auto\nCCGT\n", ""),
    ("auto_primers.fasta", "CCGT\n", ""),
])
def test_malformed_or_contradictory_native_outputs_fail_closed(tmp_path, suffix, old, new):
    auto_reports(tmp_path)
    path = tmp_path / f"result_{suffix}"
    path.write_text(path.read_text().replace(old, new, 1))
    with pytest.raises(ValueError):
        pimento_auto.parse_auto(tmp_path)


def positive_std(mode="merged"):
    return {"stage": "pimento_std", "status": "REVIEW", "mode": mode, "std_positive": True}


@pytest.mark.parametrize("screens,positive_count", [
    ([positive_std()], 1),
    ([positive_std(), {"stage": "pimento_atp", "status": "ERROR"}], 1),
    ([positive_std("rc_merged"), {"stage": "pimento_std", "status": "ERROR", "mode": "merged"}], 1),
    ([{"stage": "pimento_atp", "status": "REVIEW", "atp_5p": True, "atp_3p": False}], 1),
    ([{"stage": "pimento_atp", "status": "REVIEW", "atp_5p": False, "atp_3p": True}], 1),
    ([positive_std(), positive_std("rc_merged"),
      {"stage": "pimento_atp", "status": "REVIEW", "atp_5p": True, "atp_3p": True}], 3),
    ([{"stage": "pimento_std", "status": "PASS", "std_positive": False},
      {"stage": "pimento_atp", "status": "PASS", "atp_5p": False, "atp_3p": False}], 0),
    ([{"stage": "pimento_std", "status": "ERROR"}, {"stage": "pimento_atp", "status": "ERROR"}], 0),
    ([{"stage": "fastqc", "status": "REVIEW", "adapter_status": "WARN"}], 0),
])
def test_any_successfully_detected_positive_triggers_even_when_file_qc_is_error(screens, positive_count):
    qc = {"status": "ERROR", "screens": screens}
    original = copy.deepcopy(qc)
    assert len(pimento_auto.positive_evidence(qc)) == positive_count
    assert qc == original


def job(tmp_path, *, role="SE", layout="SE"):
    source = tmp_path / "original.fastq.gz"
    with gzip.open(source, "wb") as handle:
        handle.write(b"@synthetic\nACGTACGT\n+\nIIIIIIII\n")
    validation = tmp_path / "validation.json"
    validation.write_text(json.dumps({"status": "PASS", "effective_layout": layout,
        "files": [{"role": role, "path": str(source), **file_metadata(source)}]}))
    qc = tmp_path / "file_qc.json"
    qc.write_text(json.dumps({"status": "ERROR", "role": role, "screens": [
        {"stage": "fastqc", "status": "PASS"}, positive_std(),
        {"stage": "pimento_atp", "status": "ERROR", "reason": "missing_report"}]}))
    version = tmp_path / "version.json"
    version.write_text('{"pimento_version": "1.0.3"}')
    return SimpleNamespace(log=[str(tmp_path / "auto.log")],
        wildcards=SimpleNamespace(run="SRR1", role=role),
        input=SimpleNamespace(validation=str(validation), qc=str(qc), version=str(version)),
        output=SimpleNamespace(status=str(tmp_path / "status.json"), reports=str(tmp_path / "reports"))), source


def change_json(path, update):
    value = json.loads(Path(path).read_text())
    update(value)
    Path(path).write_text(json.dumps(value))


def result(smk):
    return json.loads(Path(smk.output.status).read_text())


@pytest.mark.parametrize("role,layout", [("SE", "SE"), ("R1", "SE"), ("R1", "PE"), ("R2", "PE"), ("ORPHAN", "PE")])
def test_worker_uses_original_file_once_and_never_changes_qc(tmp_path, monkeypatch, role, layout):
    smk, source = job(tmp_path, role=role, layout=layout)
    change_json(smk.input.qc, lambda qc: qc["screens"].extend([positive_std("rc_merged"), positive_std()]))
    original = source.read_bytes(), file_metadata(source), Path(smk.input.qc).read_bytes()
    calls = []
    def execute(argv, log, *, cwd, env):
        calls.append(argv)
        assert argv == ["pimento", "auto", "-i", str(source), "-st", "FR", "-o", "result"]
        assert all(env[key] == "1" for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"))
        auto_reports(cwd)
        return subprocess.CompletedProcess(argv, 0)
    monkeypatch.setattr(pimento_auto, "command", execute)
    pimento_auto.main(smk)
    status = result(smk)
    assert len(calls) == 1 and len(status["trigger_evidence"]) == 3
    assert (status["status"], status["file_qc_status"], status["exit_code"]) == ("PASS", "ERROR", 0)
    assert status["diagnostic_only"] and status["triggered"]
    assert status["read_match_proportion"] is None
    assert (source.read_bytes(), file_metadata(source), Path(smk.input.qc).read_bytes()) == original


@pytest.mark.parametrize("guard", ["validation_not_passed", "role_not_present", "no_positive_screen"])
def test_upstream_guard_does_not_launch_tool_or_require_version(tmp_path, monkeypatch, guard):
    smk, source = job(tmp_path)
    if guard == "validation_not_passed":
        change_json(smk.input.validation, lambda value: value.update(status="REVIEW"))
    elif guard == "role_not_present":
        smk.wildcards.role = "R2"
    else:
        change_json(smk.input.qc, lambda value: value.update(screens=[], status="PASS"))
    source.unlink()
    Path(smk.input.version).unlink()
    monkeypatch.setattr(pimento_auto, "command", lambda *a, **k: pytest.fail("Guard must prevent execution"))
    pimento_auto.main(smk)
    assert (result(smk)["status"], result(smk)["reason"]) == ("NOT_RUN", guard)


@pytest.mark.parametrize("when", ["before", "during", "missing_fingerprint"])
def test_identity_change_cannot_produce_completed_auto(tmp_path, monkeypatch, when):
    smk, source = job(tmp_path)
    if when == "before":
        source.write_bytes(b"different before tool")
    elif when == "missing_fingerprint":
        change_json(smk.input.validation, lambda value: value["files"][0].pop("inode"))
    calls = []
    def execute(argv, log, *, cwd, env):
        calls.append(argv)
        source.write_bytes(b"different during tool")
        auto_reports(cwd)
        return subprocess.CompletedProcess(argv, 0)
    monkeypatch.setattr(pimento_auto, "command", execute)
    pimento_auto.main(smk)
    assert result(smk)["status"] == "ERROR"
    assert "FASTQ identity changed" in result(smk)["error_detail"]
    assert len(calls) == int(when == "during")


def test_command_error_preserves_partial_reports_log_and_qc(tmp_path, monkeypatch):
    smk, _ = job(tmp_path)
    old_qc = Path(smk.input.qc).read_bytes()
    def execute(argv, log, *, cwd, env):
        (cwd / "result_cutoffs.tsv").write_text("")
        (cwd / "partial_bcv.tsv").write_text("partial diagnostic output\n")
        Path(log).write_text("pandas.errors.EmptyDataError: No columns to parse from file\nExit status: 1\n")
        raise subprocess.CalledProcessError(1, argv)
    monkeypatch.setattr(pimento_auto, "command", execute)
    pimento_auto.main(smk)
    status = result(smk)
    assert (status["status"], status["reason"], status["exit_code"]) == ("ERROR", "command_failed", 1)
    assert "EmptyDataError" in status["error_detail"]
    assert Path(smk.output.reports, "result_cutoffs.tsv").exists()
    assert Path(smk.output.reports, "partial_bcv.tsv").read_text() == "partial diagnostic output\n"
    assert "Exit status: 1" in Path(smk.log[0]).read_text()
    assert Path(smk.input.qc).read_bytes() == old_qc


def test_zero_exit_with_incomplete_reports_is_error(tmp_path, monkeypatch):
    smk, _ = job(tmp_path)
    monkeypatch.setattr(pimento_auto, "command", lambda argv, *a, **k: subprocess.CompletedProcess(argv, 0))
    pimento_auto.main(smk)
    assert (result(smk)["status"], result(smk)["reason"], result(smk)["exit_code"]) == (
        "ERROR", "incomplete_or_invalid_auto", 0)


@pytest.mark.parametrize("failure", ["version", "missing_tool", "terminated"])
def test_system_failures_are_not_disguised_as_qc_results(tmp_path, monkeypatch, failure):
    smk, _ = job(tmp_path)
    if failure == "version":
        Path(smk.input.version).write_text('{"pimento_version": "1.3.3"}')
        expected = RuntimeError
    else:
        def execute(argv, *args, **kwargs):
            if failure == "missing_tool":
                raise FileNotFoundError("pimento executable missing")
            raise subprocess.CalledProcessError(143, argv)
        monkeypatch.setattr(pimento_auto, "command", execute)
        expected = FileNotFoundError if failure == "missing_tool" else subprocess.CalledProcessError
    with pytest.raises(expected):
        pimento_auto.main(smk)
    assert not Path(smk.output.status).exists()
