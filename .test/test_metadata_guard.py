"""Metadata must not be regenerated underneath an already-expanded static DAG."""
from test_workflow import Workflow


def test_full_dag_refuses_scheduled_metadata_change_before_any_tools(tmp_path):
    fixture = Workflow(tmp_path)
    fixture.rows([("SRR101", "PRJNA100", "SINGLE")])
    fixture.prepare_metadata()
    before = (fixture.results / "work/metadata/status.json").read_bytes()
    output = fixture.invoke("--forcerun", "prepare_metadata", "--", "all", expected=1)
    assert "run prepare_metadata separately" in output
    assert (fixture.results / "work/metadata/status.json").read_bytes() == before
    assert not fixture.get_events()
    assert not (fixture.results / "work/validate/SRR101.json").exists()
    # The exact same metadata force is permitted as the explicit bootstrap target.
    fixture.invoke("--forcerun", "prepare_metadata", "--", "prepare_metadata")
    fixture.run()
    assert fixture.status("work/run-qc/SRR101.json")["status"] == "PASS"
