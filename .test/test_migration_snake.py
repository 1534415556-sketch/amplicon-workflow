"""Characterize native Snakemake script reruns for a narrowly audited upgrade.

These are scheduler/provenance tests, not biological FastQC replacements. They
keep normal rerun triggers enabled throughout and never edit metadata records.
"""
import json
import os
from pathlib import Path
import subprocess
import shutil


SNAKEMAKE = os.environ.get("SNAKEMAKE", "snakemake")


def call(workspace, *extra, snakefile=None):
    result = subprocess.run(
        [SNAKEMAKE, "--snakefile", str(snakefile or workspace / "Snakefile"),
         "--directory", str(workspace), "--cores", "2",
         "--runtime-source-cache-path", str(workspace / "source-cache"), *extra],
        capture_output=True, text=True, timeout=60,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    return result.stdout + result.stderr


def events(workspace):
    return (workspace / "events.txt").read_text().splitlines()


def fixture(workspace):
    script = workspace / "shared_screen.py"
    script.write_text('''
from pathlib import Path
from helper import VALUE
OBSOLETE_OPTION = True
with open("events.txt", "a") as handle:
    handle.write(snakemake.rule + ":" + str(snakemake.wildcards) + "\\n")
Path(snakemake.output[0]).write_text(str(OBSOLETE_OPTION) if snakemake.rule == "fastqc" else VALUE)
''')
    (workspace / "helper.py").write_text('VALUE = "unchanged calculation"\n')
    (workspace / "pre.py").write_text('''
from pathlib import Path
with open("events.txt", "a") as handle:
    handle.write(snakemake.rule + ":" + str(snakemake.wildcards) + "\\n")
Path(snakemake.output[0]).write_text("verified")
''')
    (workspace / "decision.py").write_text('''
from pathlib import Path
with open("events.txt", "a") as handle:
    handle.write(snakemake.rule + ":" + str(snakemake.wildcards) + "\\n")
Path(snakemake.output[0]).write_text("|".join(Path(path).read_text() for path in snakemake.input))
''')
    (workspace / "Snakefile").write_text('''
rule all:
    input: "plan.txt"
rule metadata:
    output: "metadata.txt"
    script: "pre.py"
rule validation:
    input: "metadata.txt"
    output: "validation.txt"
    script: "pre.py"
rule assets:
    output: "assets.txt"
    script: "pre.py"
rule fastqc:
    input: "validation.txt"
    output: "fastqc/{run}.txt"
    script: "shared_screen.py"
rule pimento_version:
    output: "pimento-version.txt"
    script: "shared_screen.py"
rule pimento:
    input: "fastqc/{run}.txt", "pimento-version.txt"
    output: "pimento/{run}.txt"
    script: "shared_screen.py"
rule decision:
    input: "fastqc/{run}.txt", "pimento/{run}.txt"
    output: "decision/{run}.txt"
    script: "decision.py"
rule plan:
    input: "decision/A.txt", "decision/B.txt", "assets.txt"
    output: "plan.txt"
    script: "decision.py"
''')
    call(workspace)
    old_stat = script.stat()
    initial_events = events(workspace)
    assert len(initial_events) == 11
    return script, old_stat, initial_events


def newer_script(script, workspace):
    script.write_text(script.read_text().replace("OBSOLETE_OPTION = True", "OBSOLETE_OPTION = False"))
    newest = max(path.stat().st_mtime_ns for path in workspace.rglob("*.txt"))
    os.utime(script, ns=(newest + 1_000_000_000, newest + 1_000_000_000))


def test_imported_helper_change_does_not_trigger_script_reruns(tmp_path):
    _, _, before = fixture(tmp_path)
    helper = tmp_path / "helper.py"
    helper.write_text('VALUE = "same digest algorithm implemented differently"\n')
    call(tmp_path)
    assert events(tmp_path) == before


def test_metadata_cleanup_does_not_acknowledge_script_mtime(tmp_path):
    script, _, before = fixture(tmp_path)
    newer_script(script, tmp_path)
    # Removing provenance cannot suppress the independent script-mtime trigger.
    call(tmp_path, "--cleanup-metadata", "pimento/B.txt")
    call(tmp_path)
    added = events(tmp_path)[len(before):]
    assert "fastqc:B" in added and "pimento:B" in added
    assert "pimento_version:" in added
    assert not any(event.startswith(("metadata:", "validation:", "assets:")) for event in added)


def test_audited_script_clock_and_forced_target_keep_unrelated_results(tmp_path):
    script, old_stat, before = fixture(tmp_path)
    unchanged = {name: (tmp_path / name).read_bytes() for name in (
        "metadata.txt", "validation.txt", "assets.txt", "fastqc/B.txt",
        "pimento/B.txt", "decision/B.txt", "pimento-version.txt",
    )}
    original_times = {name: (tmp_path / name).stat().st_mtime_ns for name in unchanged}
    upgraded = tmp_path / "upgraded-checkout"
    upgraded.mkdir()
    for name in ("Snakefile", "pre.py", "shared_screen.py", "helper.py", "decision.py"):
        shutil.copy2(tmp_path / name, upgraded / name)
    script = upgraded / "shared_screen.py"
    newer_script(script, tmp_path)
    # A distinct immutable source path prevents reuse of old cached script code.
    # This represents only a source-clock acknowledgement after review of an exact
    # permitted patch. The batch migration must audit hashes and preserve backups.
    os.utime(script, ns=(old_stat.st_atime_ns, old_stat.st_mtime_ns))
    call(tmp_path, "--forcerun", "fastqc/A.txt", "--", "all", "fastqc/A.txt", snakefile=upgraded / "Snakefile")
    added = events(tmp_path)[len(before):]
    assert set(added) == {"fastqc:A", "pimento:A", "decision:A", "plan:"}
    assert (tmp_path / "fastqc/A.txt").read_text() == "False"
    for name, content in unchanged.items():
        assert (tmp_path / name).read_bytes() == content
        assert (tmp_path / name).stat().st_mtime_ns == original_times[name]
    count = len(events(tmp_path))
    call(tmp_path, snakefile=upgraded / "Snakefile")
    assert len(events(tmp_path)) == count
    # Future edits remain protected by the normal CODE trigger.
    newer_script(script, tmp_path)
    call(tmp_path, snakefile=upgraded / "Snakefile")
    assert "pimento:B" in events(tmp_path)[count:]
