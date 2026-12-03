"""Regression tests for exact FastQC and PIMENTO report contracts."""

import json
from pathlib import Path
import sys
from types import SimpleNamespace
from zipfile import ZipFile

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow" / "scripts"))
import screen
from screen import parse_atp, parse_fastqc, parse_std, STD_MAX_PROPORTION


def std_reports(directory, *, proportions, count=1, text="", fasta=""):
    (directory / "all_standard_primer_proportions.txt").write_text(proportions)
    (directory / "result_std_primer_out.txt").write_text(text)
    (directory / "result_std_primers.fasta").write_text(fasta)
    log = directory / "pimento.log"
    log.write_text(f"{count} primers loaded\n")
    return log


def test_std_threshold_is_strict(tmp_path):
    log = std_reports(tmp_path, proportions="16S;515F:0.50\n")
    status = parse_std(tmp_path, log)
    assert status["std_positive"] is False
    assert status["max_proportion"] == 0.5


def test_std_preserves_pimento_boundary_actual_proportion(tmp_path):
    value = STD_MAX_PROPORTION
    log = std_reports(tmp_path, proportions=f"16S;515F:{value}\n",
                      text=f"16S\n515F: {value}", fasta=">515F\nACGT")
    status = parse_std(tmp_path, log)
    assert status["std_positive"] is True
    assert status["max_proportion"] == value


@pytest.mark.parametrize("count,proportions,reason", [
    (2, "16S;515F:0.3\n", "incomplete"),
    (1, "16S;515F:0.75\n", "conflicts"),
    (1, "16S;515F:nan\n", "Invalid"),
])
def test_std_success_alone_does_not_prove_negative(tmp_path, count, proportions, reason):
    log = std_reports(tmp_path, count=count, proportions=proportions)
    with pytest.raises(ValueError, match=reason):
        parse_std(tmp_path, log)


def test_atp_flags_are_ordered_and_complete(tmp_path):
    report = tmp_path / "result_general_primer_out.txt"
    report.write_text("0\n1\n")
    status = parse_atp(tmp_path)
    assert (status["atp_5p"], status["atp_3p"]) == (False, True)
    report.write_text("0 0\n")
    with pytest.raises(ValueError, match="two ATP flags"):
        parse_atp(tmp_path)


def test_fastqc_other_modules_are_informational(tmp_path):
    (tmp_path / "sample_fastqc.html").write_text("<html>FastQC report</html>")
    archive = tmp_path / "sample_fastqc.zip"
    with ZipFile(archive, "w") as reports:
        reports.writestr("sample_fastqc/summary.txt", "FAIL\tPer base N content\tsample.fq\n"
                         "PASS\tAdapter Content\tsample.fq\n")
        reports.writestr("sample_fastqc/fastqc_data.txt", "##FastQC\t0.11.8\n")
    status = parse_fastqc(tmp_path)
    assert status["adapter_status"] == "PASS"
    assert status["fastqc_version"] == "0.11.8"
    assert Path(status["zip_path"]) == archive


def test_version_check_leaves_fixed_report_names_outside_working_directory(tmp_path, monkeypatch):
    workdir = []

    def stub_command(args, log_path, *, cwd, capture):
        assert args == ["pimento", "--version"]
        assert capture is True
        workdir.append(Path(cwd))
        (workdir[0] / "all_standard_primer_proportions.txt").touch()
        return SimpleNamespace(stdout="pimento, version 1.0.3\n")

    monkeypatch.setattr(screen, "command", stub_command)
    output = tmp_path / "version.json"
    screen.check_pimento_version(output, tmp_path / "version.log")
    assert json.loads(output.read_text()) == {"pimento_version": "1.0.3"}
    assert not workdir[0].exists()


def test_version_mismatch_is_a_system_failure(tmp_path, monkeypatch):
    monkeypatch.setattr(screen, "command", lambda *args, **kwargs: SimpleNamespace(
        stdout="pimento, version 1.3.3\n"))
    output = tmp_path / "version.json"
    with pytest.raises(RuntimeError, match="Expected PIMENTO 1.0.3"):
        screen.check_pimento_version(output, tmp_path / "version.log")
    assert not output.exists()


@pytest.mark.parametrize("threads", [1, 2])
def test_reverse_complement_uses_seqkit_thread_flag_and_preserves_pimento_flag(tmp_path, monkeypatch, threads):
    calls = []

    def execute(args, log_path, *, cwd):
        calls.append(list(args))

    monkeypatch.setattr(screen, "command", execute)
    monkeypatch.setattr(screen, "parse_std", lambda reports, log: {"std_positive": False})
    original = tmp_path / "input.fastq.gz"
    screen.run_standard(original, tmp_path, tmp_path / "pimento.log", "rc_merged", threads)
    seqkit, pimento = calls
    assert seqkit[:4] == ["seqkit", "seq", "-r", "-p"]
    assert seqkit[seqkit.index("-j") + 1] == str(threads)
    assert "-t" not in seqkit
    assert pimento[pimento.index("-t") + 1] == str(threads)
    assert pimento[pimento.index("-m") + 1] == "0.50" and "--merged" in pimento
    assert seqkit[-1] == str(original)
    assert pimento[pimento.index("-i") + 1] != str(original)
