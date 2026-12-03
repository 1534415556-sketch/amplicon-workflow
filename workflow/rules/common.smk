def path(relative):
    return str(ROOT / relative)


def env(key):
    return config["environments"].get(key, f"../envs/{key}.yaml")


def fastq_validation_path(wc):
    return path(f"work/validate/{wc.run}.json")


def fastqc_path(wc):
    return path(f"work/fastqc/{wc.run}/{wc.role}.json")


def validation_checkpoint(wc):
    return str(checkpoints.validate_fastq.get(run=wc.run).output[0])


def fastq_input(wc):
    validation = read_json(validation_checkpoint(wc))
    for file in validation["files"]:
        if file["role"] == wc.role:
            return file["path"]
    raise ValueError(f"{wc.run} has no validated {wc.role} FASTQ")


def primer_inputs(wc):
    status = str(checkpoints.fastqc.get(run=wc.run, role=wc.role).output[0])
    if read_json(status)["status"] != "PASS":
        return []
    modes = ["merged", "rc_merged"] if single_end_screen(wc) else ["unmerged"]
    return [
        *expand(path("work/pimento/{run}/{role}/{mode}.json"), run=wc.run, role=wc.role, mode=modes),
        path(f"work/pimento/{wc.run}/{wc.role}/atp.json"),
    ]


def file_decisions(wc):
    validation = read_json(validation_checkpoint(wc))
    if validation["status"] != "PASS":
        return []
    return expand(
        path("work/file-qc/{run}/{role}.json"),
        run=wc.run,
        role=[file["role"] for file in validation["files"]],
    )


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
        from local_fastq import observation
        from fetch_metadata import read_accessions
        return observation(wc.run, config["input"], read_accessions(config["input"]["accessions"]))
    from download import cache_observation
    return cache_observation(path("download"), wc.run, path(f"work/validate/{wc.run}.json"))


def metadata_path(wc):
    return str(checkpoints.prepare_metadata.get().output.status)


from functools import lru_cache


@lru_cache(maxsize=4)
def metadata_index(filename, mtime_ns, size):
    from inputs import project_order
    by_run = {row["run_accession"]: row for row in read_json(filename)["samples"]}
    by_project = {}
    for run, sample in by_run.items():
        by_project.setdefault(sample["bioproject"], []).append(run)
    by_project = {key: sorted(value) for key, value in sorted(by_project.items())}
    order = project_order(by_project)
    priorities = {project: 80 - int(79 * rank / max(1, len(order) - 1))
                  for rank, project in enumerate(order)}
    return by_run, by_project, priorities


def metadata_indices():
    filename = metadata_path(None)
    stat = Path(filename).stat()
    return metadata_index(filename, stat.st_mtime_ns, stat.st_size)


def samples():
    return metadata_indices()[0]


def projects():
    return metadata_indices()[1]


def all_run_decisions(wc):
    return run_decisions(sorted(samples()))


def all_project_results(wc):
    return expand(path("work/project-status/{project}.json"), project=projects())


def single_end_screen(wc):
    validation = read_json(validation_checkpoint(wc))
    return validation["effective_layout"] == "SE" and wc.role in validation["selected_roles"]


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
