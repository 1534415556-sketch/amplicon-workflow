def path(relative):
    return str(ROOT / relative)


def env(key):
    return config["environments"].get(key, f"../envs/{key}.yaml")


def fastq_validation_path(wc):
    return path(f"work/validate/{wc.run}.json")


def fastqc_path(wc):
    return path(f"work/fastqc/{wc.run}/{wc.role}.json")


def candidate_roles(wc):
    if config["input"]["mode"] == "sra":
        return ["SE", "R1", "R2", "ORPHAN"]
    from local_fastq import ROLES
    return sorted({role for role, _ in local_inventory()[wc.run]["entries"] if role in ROLES})


def primer_modes(wc):
    # Effective layout is determined by the validation worker. Non-applicable
    # fixed slots produce NOT_RUN, so no per-file checkpoint is needed.
    if wc.role == "SE":
        return ["merged", "rc_merged"]
    if wc.role == "R1" and config["input"]["pair_policy"] == "r1_as_se":
        return ["unmerged", "merged", "rc_merged"]
    return ["unmerged"]


def primer_inputs(wc):
    return [
        *expand(path("work/pimento/{run}/{role}/{mode}.json"),
                run=wc.run, role=wc.role, mode=primer_modes(wc)),
        path(f"work/pimento/{wc.run}/{wc.role}/atp.json"),
    ]


def file_decisions(wc):
    return expand(path("work/file-qc/{run}/{role}.json"), run=wc.run, role=candidate_roles(wc))


def run_decisions(runs):
    return expand(path("work/run-qc/{run}.json"), run=runs)


def samba_asset_inputs(wc):
    return path("work/samba-assets.json")


def samba_fastq_inputs(wc):
    manifest = read_json(path(f"work/projects/{wc.project}.json"))["groups"][wc.layout]
    if manifest["signature"] != wc.signature:
        raise ValueError(f"Signature differs from the current plan for {manifest['analysis_group']}")
    return [file["path"] for member in manifest["members"] for file in member["files"]]


def project_plan(wc):
    return str(checkpoints.plan_project.get(project=wc.project).output[0])


def analysis_targets(wc):
    plans = read_json(project_plan(wc))["groups"]
    return [
        path(f"analysis/{plan['analysis_group']}/{plan['signature']}/status.json")
        for plan in plans.values()
    ]


def input_observation(wc):
    if config["input"]["mode"] == "fastq":
        item = local_inventory()[wc.run]
        return item["error"] or item["observed"]
    from download import cache_observation
    return cache_observation(path("download"), wc.run, path(f"work/validate/{wc.run}.json"))


def validation_inventory(wc):
    return local_inventory()[wc.run] if config["input"]["mode"] == "fastq" else None


def metadata_path(wc):
    return path("work/metadata/status.json")


from functools import lru_cache


@lru_cache(maxsize=1)
def metadata_indices():
    from fetch_metadata import read_accessions
    from inputs import project_order
    filename = Path(metadata_path(None))
    if not filename.is_file():
        raise ValueError("Metadata is not initialized; run the native prepare_metadata target before full analysis")
    status = read_json(filename)
    requested = read_accessions(config["input"]["accessions"])
    if status.get("accessions") != requested:
        raise ValueError("Metadata accession snapshot changed; run prepare_metadata and then start a fresh full DAG")
    for source in filter(None, [config["input"]["accessions"], config["metadata"]["cache"]]):
        if Path(source).stat().st_mtime_ns > filename.stat().st_mtime_ns:
            raise ValueError("Metadata input is newer than its snapshot; run prepare_metadata before full analysis")
    by_run = {row["run_accession"]: row for row in status["samples"]}
    by_project = {}
    for run, sample in by_run.items():
        by_project.setdefault(sample["bioproject"], []).append(run)
    by_project = {key: sorted(value) for key, value in sorted(by_project.items())}
    order = project_order(by_project)
    priorities = {project: 80 - int(79 * rank / max(1, len(order) - 1))
                  for rank, project in enumerate(order)}
    return by_run, by_project, priorities


@lru_cache(maxsize=1)
def local_inventory():
    from local_fastq import build_inventory
    return build_inventory(config["input"], samples())


def samples():
    return metadata_indices()[0]


def projects():
    return metadata_indices()[1]


def all_run_decisions(wc):
    return run_decisions(sorted(samples()))


def all_auto_results(wc):
    from types import SimpleNamespace
    return [path(f"work/pimento/{run}/{role}/auto.json")
            for run in sorted(samples())
            for role in candidate_roles(SimpleNamespace(run=run))]


def all_project_results(wc):
    return expand(path("work/project-status/{project}.json"), project=projects())



def samba_memory(wc):
    group = read_json(path(f"work/projects/{wc.project}.json"))["groups"][wc.layout]
    files = [file for member in group["members"] for file in member["files"]]
    reads = sum(file["reads"] for file in files)
    compressed_mb = sum(file.get("bytes", 0) for file in files) / 1024**2
    # Scheduling estimate only; no change to DADA2 and no OS memory limit.
    return max(8000, int(4000 + 100 * len(group["members"]) + reads * .001 + compressed_mb * 6))


def samba_checkout_inputs(wc):
    source = Path(config["samba"]["source"])
    git_dir = source / ".git"
    if git_dir.is_file():
        location = git_dir.read_text(encoding="utf-8").strip()
        if not location.startswith("gitdir: "):
            raise ValueError(f"Invalid Git control file for saMBA: {git_dir}")
        git_dir = (source / location.removeprefix("gitdir: ")).resolve()
    head = git_dir / "HEAD"
    if not head.is_file():
        return [str(source)]

    inputs = [source / ".git"] if (source / ".git").is_file() else []
    inputs.append(head)
    selected = head.read_text(encoding="utf-8").strip()
    if selected.startswith("ref: "):
        commondir = git_dir / "commondir"
        shared = git_dir
        if commondir.is_file():
            inputs.append(commondir)
            shared = (git_dir / commondir.read_text(encoding="utf-8").strip()).resolve()
        inputs.extend(ref for ref in [shared / selected.removeprefix("ref: "), shared / "packed-refs"]
                      if ref.is_file())
    return list(map(str, inputs))


def preprocessing_priority(wc):
    by_run, _, priorities = metadata_indices()
    return priorities[by_run[wc.run]["bioproject"]]
