#!/usr/bin/env python3
"""Read-only host/software inventory; optionally create an explicit local profile."""
import argparse
from collections import Counter
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

import yaml


def command(argv, cwd=None):
    if not shutil.which(argv[0]):
        return {"command": argv, "available": False}
    try:
        result = subprocess.run(argv, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=30, cwd=cwd)
        return {"command": argv, "returncode": result.returncode, "output": result.stdout.strip()}
    except subprocess.TimeoutExpired:
        return {"command": argv, "error": "timeout"}
    except OSError as error:
        return {"command": argv, "error": str(error)}


def sha256(path):
    value = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            value.update(block)
    return value.hexdigest()


VERSIONS = {
    "python": ["python", "--version"], "snakemake": ["snakemake", "--version"],
    "sra": ["prefetch", "--version"], "vdb_validate": ["vdb-validate", "--version"],
    "fasterq_dump": ["fasterq-dump", "--version"], "fastqc": ["fastqc", "--version"],
    "java": ["java", "-version"], "multiqc": ["multiqc", "--version"],
    "pimento": ["pimento", "--version"], "seqkit": ["seqkit", "version"],
    "R": ["Rscript", "-e", 'cat(R.version.string,"\\n"); for(p in c("dada2","tidyverse")) cat(p,as.character(packageVersion(p)),"\\n")'],
}
STAGE_TOOLS = {
    "python": ("python",), "download": ("python", "sra", "vdb_validate", "fasterq_dump"),
    "fastqc": ("python", "fastqc", "java"), "pimento": ("python", "pimento", "seqkit"),
    "multiqc": ("python", "multiqc"), "samba": ("python", "R"),
}


def resolve(value, base):
    path = Path(value).expanduser()
    return (path if path.is_absolute() else base / path).resolve()


def versions(prefix=(), names=None):
    # PIMENTO 1.0.3 can write a proportions file even for --version.
    # Isolate every probe from research directories and remove probe outputs.
    with tempfile.TemporaryDirectory(prefix="amplicon-preflight-") as temporary:
        return {name: command([*prefix, *VERSIONS[name]], cwd=temporary) for name in (names or VERSIONS)}


def environment_versions(environments, base):
    result = {}
    for stage, environment in environments.items():
        if stage not in STAGE_TOOLS:
            result[stage] = {"error": "Unknown stage"}
            continue
        if environment.endswith((".yaml", ".yml")):
            result[stage] = {"recipe": str(resolve(environment, base)), "observed": False,
                             "reason": "Recipe is not an installed environment; no installation attempted"}
            continue
        selector = ["--prefix", str(resolve(environment, base))] if "/" in environment or environment.startswith("~") else ["--name", environment]
        result[stage] = {"environment": environment, "versions": versions(["conda", "run", "--no-capture-output", *selector], STAGE_TOOLS[stage])}
    return result


def inventory(runs_path, directory=None, mapping=None):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow/scripts"))
    from fetch_metadata import read_accessions
    from local_fastq import InvalidFastq, build_inventory
    runs = read_accessions(runs_path)
    report = {"unique_runs": len(runs), "fastq_files": 0, "compressed_bytes": 0,
              "filename_layout_counts": {}, "missing_or_ambiguous": [], "runs": [],
              "note": "Filename/role and stat observations only; gzip integrity, read counts and pairing still require workflow validation"}
    if not directory and not mapping:
        report["mode"] = "accessions_only"
        return report
    settings = {"fastq_dir": str(Path(directory).resolve()) if directory else "", "fastq_map": str(Path(mapping).resolve()) if mapping else ""}
    indexed = build_inventory(settings, runs)
    layouts = Counter()
    for run in runs:
        try:
            if indexed[run]["error"]:
                raise InvalidFastq(indexed[run]["error"])
            entries = [(role, Path(path)) for role, path in indexed[run]["entries"]]
            files = []
            for role, path in entries:
                if not path.is_file():
                    raise InvalidFastq(f"Missing FASTQ: {path}")
                files.append({"role": role, "path": str(path.resolve()), "bytes": path.stat().st_size})
            roles = {row["role"] for row in files}
            layout = "PE_WITH_ORPHAN" if {"R1", "R2", "ORPHAN"} <= roles else "PE" if {"R1", "R2"} <= roles else "R1_ONLY" if "R1" in roles else "R2_ONLY" if "R2" in roles else "SE" if roles == {"SE"} else "INCOMPLETE"
            layouts[layout] += 1
            report["runs"].append({"run_accession": run, "filename_layout": layout, "files": files})
            report["fastq_files"] += len(files)
            report["compressed_bytes"] += sum(row["bytes"] for row in files)
        except (ValueError, OSError) as error:
            report["missing_or_ambiguous"].append({"run_accession": run, "reason": str(error)})
    report["filename_layout_counts"] = dict(layouts)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results-root", required=True, type=Path)
    parser.add_argument("--config", type=Path, help="Inspect named/prefix stage environments and optional input paths in a local configuration")
    parser.add_argument("--runs", type=Path, help="Accession list for a filename/stat inventory; no FASTQ records are read")
    parser.add_argument("--fastq-dir", type=Path)
    parser.add_argument("--fastq-map", type=Path)
    parser.add_argument("--samba-source", type=Path)
    parser.add_argument("--reference", type=Path)
    parser.add_argument("--hash-reference", action="store_true", help="Read the full reference and record SHA-256; may be I/O intensive")
    parser.add_argument("--write-profile", type=Path, help="Create a local profile only with explicit resource arguments")
    parser.add_argument("--require-available-cpus", type=int, help="Require at least this observed CPU capacity before creating a profile")
    parser.add_argument("--reserve-cores", type=int, default=0, help="Leave this many observed CPUs outside the workflow allocation")
    parser.add_argument("--cores", type=int)
    parser.add_argument("--mem-mb", type=int)
    parser.add_argument("--pre-cpu", type=int)
    parser.add_argument("--samba-slots", type=int)
    parser.add_argument("--samba-threads", type=int)
    parser.add_argument("--download-slots", type=int)
    parser.add_argument("--conversion-slots", type=int)
    parser.add_argument("--validation-slots", type=int)
    parser.add_argument("--fastqc-slots", type=int)
    parser.add_argument("--pimento-slots", type=int)
    args = parser.parse_args()
    root = args.results_root.expanduser().resolve(strict=True)
    if not root.is_dir():
        parser.error("--results-root must be an existing directory")
    report = {"logical_cpus": os.cpu_count(), "affinity_cpus": sorted(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else None,
              "disk": dict(zip(("total_bytes", "used_bytes", "free_bytes"), shutil.disk_usage(root))),
              "host": {}, "versions_on_current_path": {}}
    for name, argv in {"cpu": ["lscpu"], "memory": ["free", "-h"], "mount": ["findmnt", "-T", str(root)], "filesystem": ["df", "-hT", str(root)], "io": ["iostat", "-x", "1", "2"], "user_processes": ["ps", "-u", str(os.getuid()), "-o", "pid,ppid,%cpu,rss,etime,args"], "conda": ["conda", "env", "list", "--json"]}.items():
        report["host"][name] = command(argv)
    report["versions_on_current_path"] = versions()
    configuration = yaml.safe_load(args.config.read_text()) if args.config else {}
    if not isinstance(configuration, dict):
        parser.error("--config must contain a YAML mapping")
    if args.config:
        report["stage_environment_versions"] = environment_versions(configuration.get("environments", {}), args.config.resolve().parent)
    inputs = configuration.get("input", {})
    base = args.config.resolve().parent if args.config else Path.cwd()
    runs = args.runs or (resolve(inputs["accessions"], base) if inputs.get("accessions") else None)
    directory = args.fastq_dir or (resolve(inputs["fastq_dir"], base) if inputs.get("fastq_dir") else None)
    mapping = args.fastq_map or (resolve(inputs["fastq_map"], base) if inputs.get("fastq_map") else None)
    if runs:
        report["input_inventory"] = inventory(runs, directory, mapping)
    report["cgroups"] = {str(path): path.read_text().strip() for path in map(Path, ("/sys/fs/cgroup/cpu.max", "/sys/fs/cgroup/memory.max", "/sys/fs/cgroup/cpuset.cpus.effective")) if path.is_file()}
    report["note"] = "Observed availability does not establish permission to use a shared host; verify site policy. Missing PATH tools may exist in separate Conda environments."
    if not args.samba_source and configuration.get("samba", {}).get("source"):
        args.samba_source = resolve(configuration["samba"]["source"], base)
    if not args.reference and configuration.get("samba", {}).get("reference"):
        args.reference = resolve(configuration["samba"]["reference"], base)
    report["controller_python"] = {"executable": sys.executable, "version": sys.version}
    if args.samba_source:
        report["samba"] = {"commit": command(["git", "-C", str(args.samba_source), "rev-parse", "HEAD"]), "changes": command(["git", "-C", str(args.samba_source), "status", "--short"])}
    if args.reference:
        reference = args.reference.expanduser().resolve(strict=True)
        report["reference"] = {"path": str(reference), "bytes": reference.stat().st_size}
        if args.hash_reference:
            report["reference"].update(sha256=sha256(reference), gzip_validation=command(["gzip", "-t", str(reference)]))
    if args.write_profile:
        fields = ("cores", "mem_mb", "pre_cpu", "samba_slots", "samba_threads", "download_slots", "conversion_slots", "validation_slots", "fastqc_slots", "pimento_slots")
        if any(getattr(args, key) is None or getattr(args, key) <= 0 for key in fields):
            parser.error("Profile generation requires explicit positive values for all resource arguments")
        available = len(report["affinity_cpus"]) if report["affinity_cpus"] is not None else report["logical_cpus"]
        quota = report["cgroups"].get("/sys/fs/cgroup/cpu.max", "").split()
        if len(quota) == 2 and quota[0] != "max":
            available = min(available, int(quota[0]) // int(quota[1]))
        if args.require_available_cpus and available < args.require_available_cpus:
            parser.error("Observed CPU capacity is below --require-available-cpus")
        if args.reserve_cores < 0 or args.cores + args.reserve_cores > available or args.pre_cpu + args.samba_slots * args.samba_threads > args.cores:
            parser.error("Requested CPU allocation exceeds observed capacity, reserved cores or profile capacity")
        target = args.write_profile.expanduser()
        # Exclusive creation preserves existing site settings. Profile generation is opt-in.
        target.parent.mkdir(parents=True, exist_ok=True)
        profile = {"cores": args.cores, "keep-going": True, "rerun-incomplete": True, "latency-wait": 30, "scheduler": "greedy",
                   "resources": {key: getattr(args, key) for key in fields if key not in {"cores", "samba_threads"}},
                   "set-threads": {"convert_fastq": 4, "validate_fastq": 1, "fastqc": 1, "pimento_std": 2, "pimento_atp": 1, "samba_analysis": args.samba_threads}}
        with target.open("x") as stream:
            yaml.safe_dump(profile, stream, sort_keys=False)
        report["profile_created"] = str(target)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
