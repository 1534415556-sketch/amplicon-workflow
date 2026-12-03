"""Audited stopped-batch migration, recovery and native workflow regression."""
import copy
import gzip
import importlib.util
import io
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tarfile
from types import SimpleNamespace

import pytest
import yaml

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "workflow/scripts"))
import batch

spec = importlib.util.spec_from_file_location("migrate_batch", REPO / "deploy/migrate_batch.py")
migration = importlib.util.module_from_spec(spec)
spec.loader.exec_module(migration)


def git(repo, *args):
    return subprocess.check_output(["git", "-C", str(repo), *args], text=True).strip()


def commit(repo, message):
    if not (repo / ".git").exists():
        git(repo, "init", "--quiet")
    git(repo, "add", ".")
    git(repo, "-c", "user.name=Workflow Test", "-c", "user.email=workflow@example.invalid",
        "commit", "--quiet", "--allow-empty", "-m", message)


def checkouts(tmp_path, *, real=False):
    old = tmp_path / "old-checkout"
    old.mkdir()
    archive = subprocess.check_output(["git", "-C", str(REPO), "archive", "HEAD"])
    with tarfile.open(fileobj=io.BytesIO(archive)) as stream:
        stream.extractall(old, filter="data")
    # HEAD in CI is the new revision, so explicitly restore the reviewed old
    # invocation and digest helper to make the regression independent of HEAD.
    screen = old / "workflow/scripts/screen.py"
    source = screen.read_text()
    if '"--noextract"' not in source:
        source = source.replace('["fastqc", "--threads"', '["fastqc", "--noextract", "--threads"')
    screen.write_text(source)
    common = old / "workflow/scripts/common.py"
    source = common.read_text()
    start, end = source.index('def sha256(path):'), source.index('\ndef record(')
    common.write_text(source[:start] + migration.OLD_SHA_FUNCTION.strip() + '\n\n' + source[end:])
    if real:
        mock = old / ".test/mock_tools.py"
        text = mock.read_text().replace('FastQC v0.11.8', 'FastQC v0.13.0').replace('##FastQC\\t0.11.8', '##FastQC\\t0.13.0')
        # The test command double emulates the actual removed-option error.
        text = text.replace('    source = Path(ARGS[-1])\n    run = accession(source)\n    event(TOOL, run, filename=source.name)',
                            '    source = Path(ARGS[-1])\n    run = accession(source)\n    if "--noextract" in ARGS:\n        print("Unknown option: noextract", file=sys.stderr)\n        raise SystemExit(2)\n    event(TOOL, run, filename=source.name)')
        text = text.replace('    assert "--noextract" not in ARGS\n', '')
        mock.write_text(text)
    commit(old, "Old batch source fixture")
    new = tmp_path / "new-checkout"
    shutil.copytree(old, new, ignore=shutil.ignore_patterns(".git"))
    # No other scientific sources change in this narrow migration.
    for name in ("workflow/scripts/common.py", "workflow/scripts/screen.py", "workflow/scripts/batch.py", "workflow/envs/fastqc.yaml", "deploy/migrate_batch.py"):
        target = new / name
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(REPO / name, target)
    commit(new, "Compatible repair fixture")
    return old, new


def initialize(tmp_path, monkeypatch, *, real=False):
    old, new = checkouts(tmp_path, real=real)
    monkeypatch.setattr(migration, "probe_fastqc", lambda *args: {"mode":"test_observation","version":"0.13.0"})
    root = tmp_path / "results"
    runs = tmp_path / "runs.txt"
    runs.write_text("SRR150\n")
    raw = tmp_path / "raw"
    raw.mkdir()
    profile = tmp_path / "profile.yaml"
    profile.write_text(yaml.safe_dump({"cores":100,"resources":{"samba_slots":8,"pre_cpu":40},"set-threads":{"samba_analysis":8}}))
    args = batch.parser().parse_args(["--batch","study","--results-root",str(root),"--runs",str(runs),
                                     "--mode","fastq","--fastq-dir",str(raw),"--profile",str(profile),"--no-conda"])
    with monkeypatch.context() as patch:
        patch.setattr(batch, "REPO", old)
        directory, manifest = batch.prepare(args)
    work = directory / "workflow"
    for name, value in {
        "work/metadata/status.json":{"accessions":["SRR150"],"samples":[],"failures":[]},
        "work/validate/SRR150.json":{"status":"PASS","files":[]},
        "work/samba-assets.json":{"reference_sha256":"unchanged"},
    }.items():
        path = work / name
        path.parent.mkdir(parents=True,exist_ok=True)
        path.write_text(json.dumps(value))
    failed(directory, "SRR150", "Unknown option: noextract\n")
    # Tests inject stopped-process evidence on non-Linux hosts; production does not.
    monkeypatch.setattr(migration, "processes_using", lambda roots: [])
    return directory, old, new


def failed(directory, run, text):
    work = directory / "workflow"
    log = work / f"logs/fastqc/{run}/SE.log"
    log.parent.mkdir(parents=True,exist_ok=True)
    log.write_text('$ fastqc --noextract --threads 1 input.fastq.gz\n' + text)
    state = work / f"work/fastqc/{run}/SE.json"
    state.parent.mkdir(parents=True,exist_ok=True)
    state.write_text(json.dumps({"stage":"fastqc","status":"ERROR","reason":"command_failed","log_path":str(log)}))
    reports = work / f"fastqc/{run}/SE"
    reports.mkdir(parents=True,exist_ok=True)
    (reports / "partial.txt").write_text("preserve diagnostic output")
    return state


def test_plan_selection_and_preserved_site_resources(tmp_path, monkeypatch):
    directory, old, new = initialize(tmp_path,monkeypatch)
    failed(directory, "SRR151", "The FASTQ stream is unreadable\n")
    before = (directory / "batch.json").read_bytes()
    proposal = migration.plan(directory,new)
    assert [item['run_accession'] for item in proposal['selected']] == ['SRR150']
    assert proposal['resources']['cores'] == 100
    assert proposal['resources']['resources']['samba_slots'] == 8
    assert proposal['resources']['set-threads']['samba_analysis'] == 8
    assert before == (directory / 'batch.json').read_bytes()
    assert (old/'workflow/scripts/screen.py').read_text() != (new/'workflow/scripts/screen.py').read_text()


@pytest.mark.parametrize('target',['local.yaml','profile/config.yaml','accessions.txt'])
def test_snapshot_tamper_rejected(tmp_path,monkeypatch,target):
    directory,_,new=initialize(tmp_path,monkeypatch)
    with (directory/target).open('a') as stream:stream.write('\n#changed\n')
    with pytest.raises(ValueError,match='fingerprint mismatch'):
        migration.apply(directory,new)
    assert 'migration' not in migration.read(directory/'batch.json')


def test_old_or_new_source_tamper_rejected(tmp_path,monkeypatch):
    directory,old,new=initialize(tmp_path,monkeypatch)
    with (old/'workflow/scripts/common.py').open('a') as stream:stream.write('\n#changed\n')
    with pytest.raises(ValueError,match='uncommitted'):
        migration.plan(directory,new)


def test_committed_scientific_change_rejected(tmp_path,monkeypatch):
    directory,_,new=initialize(tmp_path,monkeypatch)
    with (new/'workflow/scripts/samba.py').open('a') as stream:stream.write('\n#unreviewed\n')
    commit(new,'Unreviewed method change')
    with pytest.raises(ValueError,match='Unreviewed scientific/source'):
        migration.plan(directory,new)


def test_active_task_rejected(tmp_path,monkeypatch):
    directory,_,new=initialize(tmp_path,monkeypatch)
    monkeypatch.setattr(migration,'processes_using',lambda roots:[{'pid':123,'cwd':str(directory/'workflow'),'command':'Rscript relative/path'}])
    with pytest.raises(ValueError,match='still active'):
        migration.apply(directory,new)
    assert not (directory/'migrations').exists()


def test_site_and_native_locks_are_preserved(tmp_path,monkeypatch):
    directory,_,new=initialize(tmp_path,monkeypatch)
    manifest=migration.read(directory/'batch.json')
    descriptor=batch.lock(manifest['site_lock'])
    try:
        with pytest.raises(RuntimeError,match='Another controller'):
            migration.apply(directory,new)
    finally:os.close(descriptor)
    lock=directory/'workflow/.snakemake/locks/0.output.lock'
    lock.parent.mkdir(parents=True)
    lock.write_text('pre-existing native lock\n')
    with pytest.raises(ValueError,match='Existing native'):
        migration.apply(directory,new)
    assert lock.read_text()=='pre-existing native lock\n'


def test_old_fastqc_success_is_not_falsely_relabelled(tmp_path,monkeypatch):
    directory,_,new=initialize(tmp_path,monkeypatch)
    state=failed(directory,'SRR151','diagnostic\n')
    data=migration.read(state);data.update(status='PASS',fastqc_version='0.11.8')
    state.write_text(json.dumps(data))
    with pytest.raises(ValueError,match='not 0.13.0'):
        migration.plan(directory,new)


def test_apply_backup_and_rollback_restore_without_touching_inputs(tmp_path,monkeypatch):
    directory,old,new=initialize(tmp_path,monkeypatch)
    raw=tmp_path/'raw/source.fastq.gz';raw.write_bytes(b'original input bytes')
    original={name:(directory/name).read_bytes() for name in ('batch.json','local.yaml','profile/config.yaml')}
    original_stat=raw.stat()
    result=migration.apply(directory,new)
    audit=migration.read(result['audit_path'])
    assert audit['old_manifest']==json.loads(original['batch.json'])
    manifest=migration.read(directory/'batch.json')
    assert manifest['repo']==str(new) and manifest['migration']['phase']=='prepared'
    assert manifest['workflow_source_sha256']==batch.source_identity(new)
    for name in ('local.yaml','profile/config.yaml'):
        assert (directory/name).read_bytes()==original[name]
    assert (new/'workflow/scripts/screen.py').stat().st_mtime_ns==(old/'workflow/scripts/screen.py').stat().st_mtime_ns
    changed=directory/'workflow/work/new-state.json';changed.write_text('{"status":"PASS"}')
    analysis=directory/'workflow/analysis/new-signature/result.tsv';analysis.parent.mkdir(parents=True);analysis.write_text('new scientific output retained')
    rollback=migration.rollback(directory,result['migration_id'])
    assert (directory/'batch.json').read_bytes()==original['batch.json']
    assert not changed.exists()
    assert (Path(rollback['archive'])/'workflow/work/new-state.json').exists()
    assert analysis.read_text()=='new scientific output retained'
    assert raw.read_bytes()==b'original input bytes' and raw.stat().st_mtime_ns==original_stat.st_mtime_ns


def test_backup_tamper_blocks_rollback(tmp_path,monkeypatch):
    directory,_,new=initialize(tmp_path,monkeypatch)
    result=migration.apply(directory,new)
    manifest=migration.read(directory/'batch.json')
    backup=Path(manifest['migration']['backup_path'])/'batch.json'
    backup.write_text('{}')
    with pytest.raises(ValueError,match='backup fingerprint'):
        migration.rollback(directory,result['migration_id'])


def test_proc_cwd_finds_relative_samba_command(tmp_path,monkeypatch):
    proc=tmp_path/'proc';entry=proc/'999999';entry.mkdir(parents=True)
    work=tmp_path/'batch/workflow/analysis/attempt';work.mkdir(parents=True)
    (entry/'cmdline').write_bytes(b'Rscript\0/tmp/SE_dada2.R\0output/study\0')
    (entry/'cwd').symlink_to(work,target_is_directory=True)
    monkeypatch.setattr(migration,'PROC_ROOT',proc)
    found=migration.processes_using([tmp_path/'batch/workflow'])
    assert found[0]['pid']==999999


def test_native_upgrade_retries_only_affected_fastqc_and_reuses_prior_stages(tmp_path,monkeypatch):
    import test_workflow
    old,new=checkouts(tmp_path,real=True)
    monkeypatch.setattr(migration,"probe_fastqc",lambda *args:{"mode":"test_observation","version":"0.13.0"})
    workspace=tmp_path/'fixture';workspace.mkdir()
    monkeypatch.setattr(test_workflow,'REPO',old)
    monkeypatch.setattr(test_workflow,'MOCK_TOOLS',old/'.test/mock_tools.py')
    fixture=test_workflow.Workflow(workspace)
    fixture.rows([('SRR150','PRJNA500','SINGLE')])
    raw=workspace/'raw';raw.mkdir()
    (raw/'SRR150.fastq.gz').write_bytes(gzip.compress(test_workflow.fastq_text('SRR150','',2).encode(),mtime=0))
    profile=tmp_path/'profile.yaml';profile.write_text('cores: 100\nresources:\n  samba_slots: 8\n  pre_cpu: 40\nset-threads:\n  samba_analysis: 8\n')
    config=dict(fixture.config);config['metadata']['cache']=str(fixture.samples)
    site=tmp_path/'site.yaml';site.write_text(yaml.safe_dump(config))
    args=batch.parser().parse_args(['--batch','native','--results-root',str(tmp_path/'results'),
                                   '--runs',fixture.config['input']['accessions'],'--mode','fastq','--fastq-dir',str(raw),
                                   '--config',str(site),'--profile',str(profile),'--no-conda','--snakemake',test_workflow.SNAKEMAKE])
    with monkeypatch.context() as patch:
        patch.setattr(batch,'REPO',old)
        directory,manifest=batch.prepare(args)
    command=batch.snakemake_command(directory,manifest)
    command+=['--runtime-source-cache-path',str(tmp_path/'old-source-cache')]
    done=subprocess.run(command,env=fixture.env,capture_output=True,text=True,timeout=90)
    assert done.returncode==0,done.stdout+done.stderr
    state=directory/'workflow/work/fastqc/SRR150/SE.json'
    assert migration.read(state)['status']=='ERROR'
    preserved=[directory/'workflow/work/metadata/status.json',directory/'workflow/work/validate/SRR150.json',directory/'workflow/work/samba-assets.json']
    before={str(path):(path.read_bytes(),path.stat().st_mtime_ns) for path in preserved}
    monkeypatch.setattr(migration,'processes_using',lambda roots:[])
    result=migration.apply(directory,new)
    migrated=migration.read(directory/'batch.json')
    forced=batch.snakemake_command(directory,migrated)+['--runtime-source-cache-path',str(tmp_path/'new-source-cache'),
                                                       '--forcerun',str(state),'--','all',str(state)]
    done=subprocess.run(forced,env=fixture.env,capture_output=True,text=True,timeout=90)
    assert done.returncode==0,done.stdout+done.stderr
    assert migration.read(state)['status']=='PASS'
    assert migration.read(directory/'workflow/work/run-qc/SRR150.json')['status']=='PASS'
    assert migration.read(directory/'workflow/work/projects/PRJNA500.json')['groups']['SE']
    for path in preserved:
        assert (path.read_bytes(),path.stat().st_mtime_ns)==before[str(path)]
    assert not fixture.get_events('prefetch') and not fixture.get_events('fasterq-dump')


def test_rollback_failure_blocks_resume_and_can_retry(tmp_path, monkeypatch):
    directory,old,new=initialize(tmp_path,monkeypatch)
    result=migration.apply(directory,new)
    real_copy=migration.copy_path
    def fail(source,target):
        if source.name == "work":
            raise OSError("simulated disk failure")
        return real_copy(source,target)
    with monkeypatch.context() as patch:
        patch.setattr(migration,"copy_path",fail)
        with pytest.raises(OSError,match="simulated disk"):
            migration.rollback(directory,result["migration_id"])
    assert migration.read(directory/"batch.json")["migration"]["phase"] == "rolling_back"
    args=batch.parser().parse_args(["--batch",directory.name,"--results-root",str(directory.parent),"--resume"])
    with pytest.raises(ValueError,match="rollback is in progress"):
        batch.load_batch(args)
    migration.rollback(directory,result["migration_id"])
    assert migration.read(directory/"batch.json")["repo"] == str(old)


def test_analysis_small_states_restore_and_new_data_are_retained(tmp_path,monkeypatch):
    directory,_,new=initialize(tmp_path,monkeypatch)
    state=directory/'workflow/analysis/PRJNA1__SE/signature/status.json'
    state.parent.mkdir(parents=True)
    state.write_text('{"status":"ERROR"}')
    result=migration.apply(directory,new)
    state.write_text('{"status":"PASS"}')
    fresh=directory/'workflow/analysis/PRJNA2__SE/new/status.json'
    fresh.parent.mkdir(parents=True)
    fresh.write_text('{"status":"PASS"}')
    table=fresh.parent/'outputs.tsv';table.write_text('retained scientific result')
    rollback=migration.rollback(directory,result['migration_id'])
    assert migration.read(state)['status']=='ERROR'
    assert not fresh.exists() and table.exists()
    assert (Path(rollback['archive'])/fresh.relative_to(directory)).exists()


def test_existing_fastqc_version_must_be_observed(tmp_path,monkeypatch):
    def completed(*args,**kwargs):
        assert args[0]==['conda','run','--name','fastqc','fastqc','--version']
        return SimpleNamespace(returncode=0,stdout='FastQC v0.13.0\n',stderr='')
    monkeypatch.setattr(migration.subprocess,'run',completed)
    result=migration.probe_fastqc({'environments':{'fastqc':'fastqc'}},{'deploy_conda':True},tmp_path)
    assert result['mode']=='observed_executable'
    monkeypatch.setattr(migration.subprocess,'run',lambda *a,**k:SimpleNamespace(returncode=0,stdout='FastQC v0.11.8\n',stderr=''))
    with pytest.raises(ValueError,match='must be 0.13.0'):
        migration.probe_fastqc({'environments':{'fastqc':'fastqc'}},{'deploy_conda':True},tmp_path)
