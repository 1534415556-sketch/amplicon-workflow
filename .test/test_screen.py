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


@pytest.mark.parametrize("version", ["0.11.8", "0.13.0"])
def test_fastqc_other_modules_are_informational(tmp_path, version):
    (tmp_path / "sample_fastqc.html").write_text("<html>FastQC report</html>")
    archive = tmp_path / "sample_fastqc.zip"
    with ZipFile(archive, "w") as reports:
        reports.writestr("sample_fastqc/summary.txt", "FAIL\tPer base N content\tsample.fq\n"
                         "PASS\tAdapter Content\tsample.fq\n")
        reports.writestr("sample_fastqc/fastqc_data.txt", f"##FastQC\t{version}\n")
    status = parse_fastqc(tmp_path)
    assert status["adapter_status"] == "PASS"
    assert status["fastqc_version"] == version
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


@pytest.mark.parametrize("adapter,status", [("PASS","PASS"),("WARN","REVIEW"),("FAIL","REVIEW")])
def test_fastqc_013_cli_keeps_adapter_gate(tmp_path, monkeypatch, adapter, status):
    reports = tmp_path / "reports"
    output = tmp_path / "status.json"
    source = tmp_path / "input.fastq.gz"
    source.write_bytes(b"synthetic command fixture")
    from download import file_metadata
    validation = tmp_path / "validation.json"
    validation.write_text(json.dumps({"status":"PASS", "files":[{"role":"SE", "path":str(source), **file_metadata(source)}],
                                      "effective_layout":"SE", "selected_roles":["SE"]}))
    log = tmp_path / "fastqc.log"
    def execute(args, log_path, *, cwd):
        assert args == ["fastqc", "--threads", "1", "--outdir", str(reports), str(source)]
        (reports / "input_fastqc.html").write_text("<html>FastQC</html>")
        with ZipFile(reports / "input_fastqc.zip", "w") as archive:
            archive.writestr("input_fastqc/summary.txt", f"FAIL\tPer base sequence quality\tinput.fastq.gz\n{adapter}\tAdapter Content\tinput.fastq.gz\n")
            archive.writestr("input_fastqc/fastqc_data.txt", "##FastQC\t0.13.0\n")
    monkeypatch.setattr(screen, "command", execute)
    smk = SimpleNamespace(params=SimpleNamespace(stage="fastqc"),log=[str(log)],
                          wildcards=SimpleNamespace(role="SE"),input=SimpleNamespace(validation=str(validation)),
                          output=SimpleNamespace(status=str(output),reports=str(reports)),threads=1)
    screen.main(smk)
    record = json.loads(output.read_text())
    assert record["status"] == status
    assert record["adapter_status"] == adapter
    assert record["fastqc_version"] == "0.13.0"


def guarded_job(tmp_path, *, stage="pimento_std", role="SE", mode="merged", validation_status="PASS",
                effective_layout="SE", selected_roles=None, fastqc_status="PASS"):
    from download import file_metadata
    source = tmp_path / "input.fastq.gz"
    source.write_bytes(b"synthetic read-only screening input")
    validation = tmp_path / "validation.json"
    item = {"role":role, "path":str(source), **file_metadata(source)}
    validation.write_text(json.dumps({"status":validation_status, "files":[item],
                                      "effective_layout":effective_layout, "selected_roles":selected_roles or [role]}))
    fastqc = tmp_path / "fastqc.json"
    fastqc.write_text(json.dumps({"status":fastqc_status}))
    version = tmp_path / "version.json"
    version.write_text('{"pimento_version":"1.0.3"}')
    return SimpleNamespace(params=SimpleNamespace(stage=stage), log=[str(tmp_path/"screen.log")],
                           wildcards=SimpleNamespace(role=role, mode=mode),
                           input=SimpleNamespace(validation=str(validation), fastqc=str(fastqc), version=str(version)),
                           output=SimpleNamespace(status=str(tmp_path/"status.json"), reports=str(tmp_path/"reports")),
                           threads=2), source


@pytest.mark.parametrize("settings,reason", [
    ({"validation_status":"REVIEW"}, "validation_not_passed"),
    ({"fastqc_status":"ERROR"}, "fastqc_not_passed"),
    ({"role":"R1", "mode":"merged", "effective_layout":"PE", "selected_roles":["R1","R2"]}, "mode_not_applicable"),
    ({"role":"R1", "mode":"unmerged", "effective_layout":"SE"}, "mode_not_applicable"),
    ({"role":"ORPHAN", "mode":"merged", "effective_layout":"PE", "selected_roles":["R1","R2"]}, "mode_not_applicable"),
])
def test_guarded_slots_do_not_execute_tools(tmp_path, monkeypatch, settings, reason):
    job, _ = guarded_job(tmp_path, **settings)
    monkeypatch.setattr(screen, "command", lambda *a, **k: pytest.fail("Guarded tool must not execute"))
    monkeypatch.setattr(screen, "run_standard", lambda *a, **k: pytest.fail("Guarded STD must not execute"))
    screen.main(job)
    result = json.loads(Path(job.output.status).read_text())
    assert (result["status"], result["reason"]) == ("NOT_RUN", reason)


def test_absent_role_guard_precedes_file_access(tmp_path, monkeypatch):
    job, source = guarded_job(tmp_path, stage="fastqc")
    job.wildcards.role = "R2"
    source.unlink()
    monkeypatch.setattr(screen, "command", lambda *a, **k: pytest.fail("Absent role must not execute"))
    screen.main(job)
    assert json.loads(Path(job.output.status).read_text())["reason"] == "role_not_present"


@pytest.mark.parametrize("mode", ["merged", "rc_merged"])
def test_r1_as_single_end_executes_both_required_modes(tmp_path, monkeypatch, mode):
    job, source = guarded_job(tmp_path, role="R1", mode=mode, effective_layout="SE")
    called = []
    def standard(fastq, reports, log, selected_mode, threads):
        called.append((fastq, selected_mode))
        return {"std_positive":False}
    monkeypatch.setattr(screen, "run_standard", standard)
    screen.main(job)
    assert called == [(source, mode)]
    assert json.loads(Path(job.output.status).read_text())["status"] == "PASS"


@pytest.mark.parametrize("when", ["before", "during", "missing_fingerprint"])
def test_changed_raw_identity_stops_without_terminal_pass(tmp_path, monkeypatch, when):
    job, source = guarded_job(tmp_path)
    if when == "before":
        source.write_bytes(b"changed before screening")
    elif when == "missing_fingerprint":
        validation = json.loads(Path(job.input.validation).read_text())
        validation["files"][0].pop("inode")
        Path(job.input.validation).write_text(json.dumps(validation))
    def standard(*args):
        assert when == "during", "Changed input must stop before running the tool"
        source.write_bytes(b"changed during screening")
        return {"std_positive":False}
    monkeypatch.setattr(screen, "run_standard", standard)
    with pytest.raises(RuntimeError, match="FASTQ changed"):
        screen.main(job)
    assert not Path(job.output.status).exists()
