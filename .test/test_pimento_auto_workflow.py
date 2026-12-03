"""AUTO is an original-file diagnostic branch, independent of QC admission."""

from collections import Counter
import gzip
import json

from mock_tools import fastq_text
from test_scheduler_regression import snapshot
from test_workflow import Workflow, tsv


def test_auto_positive_signals_errors_layouts_and_native_resumption(tmp_path):
    fixture = Workflow(tmp_path)
    roles = {
        "SRR101": ("SE",),
        "SRR103": ("R1", "R2", "ORPHAN"),
        "SRR104": ("R1",),
        "SRR112": ("SE",),
        "SRR113": ("SE",),
        "SRR116": ("R1", "R2"),
        "SRR117": ("SE",),
        "SRR118": ("SE",),
        "SRR119": ("SE",),
        "SRR120": ("SE",),
        "SRR121": ("SE",),
    }
    raw = tmp_path / "raw"
    raw.mkdir()
    for run, members in roles.items():
        for role in members:
            suffix = {"SE": "", "ORPHAN": "", "R1": "_1", "R2": "_2"}[role]
            (raw / f"{run}{suffix}.fastq.gz").write_bytes(
                gzip.compress(fastq_text(run, suffix, 2).encode(), mtime=0))
    fixture.rows([(run, f"PRJNA{index + 700}", "PAIRED" if "R1" in members else "SINGLE")
                  for index, (run, members) in enumerate(roles.items())])
    fixture.config["input"].update(mode="fastq", fastq_dir=str(raw), pair_policy="r1_as_se")
    fixture.save_config()
    fixture.env["TEST_PIMENTO_CASES"] = json.dumps({
        "SRR104": {"std": True},
        "SRR112": {"auto_wait_for_run": "SRR101"},
        "SRR117": {"std": True, "atp": True},
        "SRR118": {"std": True, "atp": "error"},
        "SRR119": {"std": "missing", "atp": True},
        "SRR120": {"std": True, "auto": "error"},
        "SRR121": {"atp": True, "auto": "missing"},
    })
    originals = snapshot(raw.iterdir())
    fixture.run("--keep-going")

    expected = {
        ("SRR103", "ORPHAN"), ("SRR104", "R1"), ("SRR112", "SE"),
        ("SRR113", "SE"), ("SRR116", "R1"), ("SRR117", "SE"),
        ("SRR118", "SE"), ("SRR119", "SE"), ("SRR120", "SE"), ("SRR121", "SE"),
    }
    auto_events = fixture.get_events("pimento_auto")
    expected_files = Counter((run, f"{run}{'_1' if role == 'R1' else ''}.fastq.gz")
                             for run, role in expected)
    assert Counter((entry["run"], entry["filename"]) for entry in auto_events) == expected_files
    assert not any(entry["merged"] for entry in auto_events)
    for run, members in roles.items():
        for role in members:
            auto = fixture.status(f"work/pimento/{run}/{role}/auto.json")
            if (run, role) not in expected:
                assert auto["status"] == "NOT_RUN", auto
            elif run in {"SRR120", "SRR121"}:
                assert auto["status"] == "ERROR", auto
            else:
                assert auto["status"] == "PASS", auto

    # A positive result is diagnostic only, even when another required screen
    # failed. AUTO cannot turn any Run into an automatic saMBA admission.
    for run in roles:
        expected_status = ("PASS" if run in {"SRR101", "SRR103"}
                           else "ERROR" if run in {"SRR118", "SRR119"} else "REVIEW")
        assert fixture.status(f"work/run-qc/{run}.json")["status"] == expected_status
    assert fixture.status("work/validate/SRR104.json")["effective_layout"] == "SE"
    orphan = fixture.status("work/run-qc/SRR103.json")
    assert orphan["ignored_roles"] == ["ORPHAN"]
    assert {row["run_accession"] for row in tsv(fixture.results / "reports/fastq_ready_auto.tsv")} == {
        "SRR101", "SRR103",
    }
    assert {entry["run"] for entry in fixture.get_events("samba")} == {"SRR101", "SRR103"}
    rows = tsv(fixture.results / "reports/pimento_auto_results.tsv")
    assert len(rows) == sum(map(len, roles.values()))
    details = {(row["run_accession"], row["role"]): row for row in rows}
    assert details["SRR103", "ORPHAN"]["original_status"] == "PASS"
    assert details["SRR103", "ORPHAN"]["file_qc_status"] == "REVIEW"
    assert details["SRR118", "SE"]["original_status"] == "ERROR"
    assert details["SRR119", "SE"]["original_status"] == "ERROR"
    assert details["SRR120", "SE"]["auto_status"] == "ERROR"
    assert details["SRR120", "SE"]["original_status"] == "REVIEW"
    candidates = json.loads(details["SRR112", "SE"]["candidates_json"])
    assert {item["strand"] for item in candidates} == {"F", "R"}
    assert details["SRR112", "SE"]["read_match_proportion"] == ""
    manual = {row["run_accession"]: row for row in tsv(fixture.results / "reports/manual_review_runs.tsv")}
    assert json.loads(manual["SRR112"]["auto_details"])
    assert "SRR118" not in manual and "SRR119" not in manual
    assert snapshot(raw.iterdir()) == originals

    # Native provenance must reuse every completed diagnostic, including
    # structured terminal AUTO errors, rather than run them indefinitely.
    completed = fixture.get_events()
    statuses = snapshot(fixture.results.glob("work/pimento/*/*/*.json"))
    fixture.run("--keep-going")
    assert fixture.get_events() == completed
    assert snapshot(fixture.results.glob("work/pimento/*/*/*.json")) == statuses
