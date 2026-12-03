"""Static screening slots must preserve required evidence and selected mate QC."""
import copy
import json
from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow/scripts"))
from decide import aggregate, decide_file, decide_run


def write(path, value):
    path.write_text(json.dumps(value))
    return path


def screening(tmp, *, role="SE", single=True):
    fastqc = {"stage":"fastqc", "role":role, "status":"PASS", "adapter_status":"PASS",
              "reason":"adapter_pass", "log_path":"fastqc.log"}
    primers = [{"stage":"pimento_std", "role":role, "mode":mode, "status":"PASS",
                "std_positive":False, "reason":"std_negative", "log_path":f"{mode}.log"}
               for mode in (["merged", "rc_merged"] if single else ["unmerged"])]
    primers.append({"stage":"pimento_atp", "role":role, "mode":"atp", "status":"PASS",
                    "atp_5p":False, "atp_3p":False, "reason":"atp_negative", "log_path":"atp.log"})
    def decide(records=None):
        records = primers if records is None else records
        return decide_file(write(tmp/"fastqc.json", fastqc),
                           [write(tmp/f"screen-{i}.json", item) for i,item in enumerate(records)],
                           role, tmp/"file.log", single)
    return fastqc, primers, decide


@pytest.mark.parametrize("role,single", [("SE",True),("R1",True),("R1",False),("R2",False),("ORPHAN",False)])
def test_exact_required_negatives_pass(tmp_path, role, single):
    _, _, decide = screening(tmp_path, role=role, single=single)
    assert decide()["status"] == "PASS"


@pytest.mark.parametrize("missing", ["rc_merged", "atp"])
def test_missing_required_mode_cannot_pass(tmp_path, missing):
    _, records, decide = screening(tmp_path)
    with pytest.raises(ValueError, match="required screening"):
        decide([item for item in records if item["mode"] != missing])


@pytest.mark.parametrize("mode", ["merged", "atp"])
def test_duplicate_modes_cannot_replace_required_evidence(tmp_path, mode):
    _, records, decide = screening(tmp_path)
    duplicate = copy.deepcopy(next(item for item in records if item["mode"] == mode))
    if mode == "merged":
        records = [item for item in records if item["mode"] != "rc_merged"]
    with pytest.raises(ValueError, match="duplicate detection"):
        decide([*records, duplicate])


def test_only_not_run_extra_modes_are_ignored(tmp_path):
    _, records, decide = screening(tmp_path, role="R1", single=True)
    extra = {"stage":"pimento_std", "role":"R1", "mode":"unmerged", "status":"NOT_RUN",
             "reason":"mode_not_applicable", "log_path":"unmerged.log"}
    assert decide([*records, extra])["status"] == "PASS"
    extra.update(status="ERROR", reason="command_failed")
    with pytest.raises(ValueError, match="Non-applicable"):
        decide([*records, extra])


@pytest.mark.parametrize("status", ["ERROR", "PENDING", "REVIEW", "NOT_RUN"])
def test_required_nonpass_never_becomes_pass(tmp_path, status):
    _, records, decide = screening(tmp_path)
    records[0]["status"] = status
    if status == "REVIEW":
        records[0]["std_positive"] = True
    assert decide()["status"] == status


def test_positive_atp_candidate_requires_all_standard_negatives(tmp_path):
    _, records, decide = screening(tmp_path)
    records[-1].update(status="REVIEW", atp_3p=True)
    result = decide()
    assert result["status"] == "REVIEW" and result["auto_candidate"]
    records[0].update(status="REVIEW", std_positive=True)
    assert not decide()["auto_candidate"]


@pytest.mark.parametrize("invalid", ["std_positive", "atp_5p", "adapter_status", "role", "status"])
def test_contradictory_or_unidentified_evidence_is_rejected(tmp_path, invalid):
    fastqc, records, decide = screening(tmp_path)
    if invalid == "std_positive":
        records[0][invalid] = True
    elif invalid == "atp_5p":
        records[-1][invalid] = True
    elif invalid == "adapter_status":
        fastqc[invalid] = "FAIL"
    elif invalid == "role":
        records[0][invalid] = "R2"
    else:
        records[0][invalid] = "BROKEN"
    with pytest.raises(ValueError):
        decide()


def test_unrecognized_or_empty_aggregation_cannot_pass():
    for records in ([], [{"status":"UNKNOWN"}], [{}]):
        with pytest.raises(ValueError, match="recognized status"):
            aggregate(records)


def run_records(tmp_path):
    validation = {"status":"PASS", "reason":"paired", "log_path":"validate.log",
                  "files":[{"role":"R1"},{"role":"R2"},{"role":"ORPHAN"}],
                  "selected_roles":["R1","R2"], "actual_layout":"PE_WITH_ORPHAN", "effective_layout":"PE"}
    files = [{"role":role, "status":"PASS", "reason":"screening_complete", "screens":[]}
             for role in ("R1","R2")]
    files.append({"role":"ORPHAN", "status":"REVIEW", "reason":"screening_complete",
                  "screens":[{"status":"REVIEW","reason":"std_positive","log_path":"orphan.log"}]})
    def decide(records=None):
        records = files if records is None else records
        return decide_run(write(tmp_path/"validation.json", validation),
                          [write(tmp_path/f"file-{i}.json", item) for i,item in enumerate(records)],
                          {"run_accession":"SRR1", "bioproject":"PRJNA1", "library_layout":"PAIRED"}, tmp_path/"run.log")
    return files, decide


def test_orphan_failure_remains_diagnostic_without_excluding_valid_pair(tmp_path):
    _, decide = run_records(tmp_path)
    result = decide()
    assert result["status"] == "PASS"
    assert len(result["failures"]) == 1 and result["failures"][0]["diagnostic_only"]


def test_both_selected_mates_are_required_and_unique(tmp_path):
    files, decide = run_records(tmp_path)
    with pytest.raises(ValueError, match="missing a file decision"):
        decide([item for item in files if item["role"] != "R2"])
    with pytest.raises(ValueError, match="duplicate file decisions"):
        decide([*files, copy.deepcopy(files[0])])


def test_unexpected_absent_role_error_is_not_ignored(tmp_path):
    files, decide = run_records(tmp_path)
    absent = {"role":"SE", "status":"NOT_RUN", "reason":"role_not_present", "screens":[]}
    assert decide([*files, absent])["status"] == "PASS"
    absent.update(status="ERROR", reason="command_failed")
    with pytest.raises(ValueError, match="absent from validation"):
        decide([*files, absent])
