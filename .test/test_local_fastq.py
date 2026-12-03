"""Read-only input routing, pairing policy and fingerprint regression cases."""
import gzip
import json
import os
from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow/scripts"))
from common import write_json
from local_fastq import locate, observation, validate_local
from download import InvalidFastq, inspect_fastqs, validate
from inputs import validate_paths, project_order
from plan import plan_project


def fq(path, reads=2):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(gzip.compress(b'@x\nACGT\n+\nIIII\n' * reads, mtime=0))
    return path


def settings(path, policy="review"):
    return {"fastq_dir": str(path), "fastq_map": "", "pair_policy": policy}


def check(tmp, run="SRR1", policy="review", cfg=None):
    return validate_local(run, "PRJNA1", "SINGLE", cfg or settings(tmp / "input", policy),
                          tmp / "output", ["SRR1", "ERR2"], tmp / "validation.log")


@pytest.mark.parametrize("folder", ["", "SRR1"])
def test_flat_and_run_subdirectory_without_markers(tmp_path, folder):
    original = fq(tmp_path / "input" / folder / "SRR1.fastq.gz")
    before = original.read_bytes(), original.stat().st_mtime_ns
    fq(tmp_path / "input" / "ERR99.fastq.gz")
    result = check(tmp_path)
    assert result["status"] == "PASS" and result["actual_layout"] == "SE"
    assert len(result["files"]) == 1
    assert before == (original.read_bytes(), original.stat().st_mtime_ns)
    assert not (original.parent / "validated.json").exists()


def test_relative_map_arbitrary_filename(tmp_path):
    fq(tmp_path / "input" / "reads.fq.gz")
    mapping = tmp_path / "map.tsv"
    mapping.write_text('run_accession\trole\tpath\nSRR1\tSE\tinput/reads.fq.gz\n')
    result = check(tmp_path, cfg={"fastq_dir": "", "fastq_map": str(mapping), "pair_policy": "review"})
    assert result["status"] == "PASS"
    assert result["files"][0]["original_role"] == "SE"


@pytest.mark.parametrize("parts,layout,status,selected", [
    ({"_1": 2,"_2": 2}, "PE", "PASS", ["R1","R2"]),
    ({"_1": 2,"_2": 2,"": 1}, "PE_WITH_ORPHAN", "PASS", ["R1","R2"]),
    ({"_1": 2}, "R1_ONLY", "PASS", ["R1"]),
    ({"_1": 2,"_2": 1}, "PAIR_MISMATCH", "PASS", ["R1"]),
    ({"_2": 2}, "R2_ONLY", "REVIEW", []),
])
def test_r1_as_se_policy(tmp_path, parts, layout, status, selected):
    for suffix, reads in parts.items():
        fq(tmp_path / "input" / f"SRR1{suffix}.fastq.gz", reads)
    result = check(tmp_path, policy="r1_as_se")
    assert (result["actual_layout"], result["status"], result["selected_roles"]) == (layout,status,selected)
    if selected == ["R1"]:
        assert result["effective_layout"] == "SE" and result["pairing_reason"]
        assert result["files"][0]["role"] == "R1"
        assert check(tmp_path)["status"] == "REVIEW"


def test_missing_and_corrupt_are_terminal_and_changes_observed(tmp_path):
    (tmp_path / "input").mkdir()
    config = settings(tmp_path / "input")
    before = observation("SRR1", config, ["SRR1"])
    assert check(tmp_path)["status"] == "ERROR"
    path = fq(tmp_path / "input/SRR1.fastq.gz")
    assert observation("SRR1", config, ["SRR1"]) != before
    path.write_bytes(path.read_bytes()[:-6])
    assert check(tmp_path)["status"] == "ERROR"


def test_paths_resolved_against_writable_output(tmp_path):
    source = fq(tmp_path / "output" / "SRR1.fastq.gz")
    (tmp_path / "input").mkdir()
    (tmp_path / "input/SRR1.fastq.gz").symlink_to(source)
    result = check(tmp_path)
    assert result["status"] == "ERROR" and "overlaps" in result["error_detail"]
    assert source.is_file()


def test_duplicate_location_and_shared_map_identity(tmp_path):
    source = fq(tmp_path / "input/SRR1.fastq.gz")
    fq(tmp_path / "input/SRR1/SRR1.fastq.gz")
    assert check(tmp_path)["status"] == "ERROR"
    mapping = tmp_path / "map.tsv"
    mapping.write_text(f'run_accession\trole\tpath\nSRR1\tSE\t{source}\nERR2\tSE\t{source}\n')
    assert check(tmp_path, cfg={"fastq_dir":"", "fastq_map":str(mapping), "pair_policy":"review"})["status"] == "ERROR"


def test_group_normalizes_r1_role_without_changing_source(tmp_path):
    source = fq(tmp_path / "input/SRR1_1.fastq.gz")
    decision = {**check(tmp_path, policy="r1_as_se"), "run_accession":"SRR1"}
    status = tmp_path / "run.json"
    assets = tmp_path / "assets.json"
    write_json(status, decision)
    write_json(assets, {"method":"fixture"})
    group = plan_project("PRJNA1", [status], assets)["groups"]["SE"]
    member = group["members"][0]
    assert member["files"][0]["role"] == "SE"
    assert member["files"][0]["original_role"] == "R1"
    assert member["files"][0]["path"] == str(source)
    assert source.name == "SRR1_1.fastq.gz"


def test_external_sra_is_never_cleaned_up(tmp_path):
    cache = tmp_path / "cache"
    pending = cache / ".converted/SRR1"
    fq(pending / "SRR1.fastq.gz")
    archive = cache / "sra/SRR1/SRR1.sra"
    archive.parent.mkdir(parents=True)
    archive.write_text("external SRA without workflow ownership")
    result = validate("SRR1", "PRJNA1", cache, None, "SINGLE", {"status":"PASS"},
                      {"status":"NOT_RUN", "source":"converted"}, tmp_path / "log")
    assert result["status"] == "PASS" and archive.exists()


def test_project_order_starts_large_projects_early():
    projects = {f"PRJNA{i}": range(i) for i in range(1,11)}
    order = project_order(projects)
    assert order[:3] == ["PRJNA1","PRJNA2","PRJNA10"]
    assert set(order) == set(projects)


def test_explicit_missing_r2_has_same_policy_as_directory(tmp_path):
    source = fq(tmp_path / 'input/SRR1_1.fastq.gz')
    mapping = tmp_path / 'map.tsv'
    mapping.write_text(f'run_accession\trole\tpath\nSRR1\tR1\t{source}\nSRR1\tR2\tmissing.fastq.gz\n')
    result = check(tmp_path, cfg={'fastq_dir':'', 'fastq_map':str(mapping), 'pair_policy':'r1_as_se'})
    assert result['status'] == 'PASS' and result['actual_layout'] == 'R1_ONLY'
    assert result['missing_files'][0]['role'] == 'R2'
    assert 'Missing mapped' in result['error_detail']


def test_same_file_hardlinked_across_roles_is_not_pair(tmp_path):
    source = fq(tmp_path / 'input/SRR1_1.fastq.gz')
    os.link(source, source.with_name('SRR1_2.fastq.gz'))
    assert check(tmp_path)['status'] == 'ERROR'


def test_nested_managed_directory_link_rejected(tmp_path):
    source = tmp_path / 'input'
    source.mkdir()
    output = tmp_path / 'output'
    (output / 'pimento').mkdir(parents=True)
    (output / 'pimento/SRR1').symlink_to(source, target_is_directory=True)
    config = {'input':{'mode':'fastq','accessions':str(tmp_path/'runs.txt'), **settings(source)},
              'metadata':{'cache':''}, 'samba':{'source':str(tmp_path/'samba'),'reference':str(tmp_path/'ref')},
              'output_dir':str(output)}
    with pytest.raises(Exception, match='Managed directory'):
        validate_paths(config)


def test_external_original_cannot_be_reached_through_log_symlink(tmp_path):
    source = fq(tmp_path / 'input/SRR1.fastq.gz')
    target = tmp_path / 'output/logs/fastqc/SRR1/SE.log'
    target.parent.mkdir(parents=True)
    target.symlink_to(source)
    config = {'input':{'mode':'fastq','accessions':str(tmp_path/'runs.txt'), **settings(source.parent)},
              'metadata':{'cache':''}, 'samba':{'source':str(tmp_path/'samba'),'reference':str(tmp_path/'ref')},
              'output_dir':str(tmp_path/'output')}
    original = source.read_bytes()
    with pytest.raises(Exception, match='Writable managed file'):
        validate_paths(config)
    assert source.read_bytes() == original
