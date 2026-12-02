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
    modes = ["merged", "rc_merged"] if wc.role == "SE" else ["unmerged"]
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


def observed_fastq_inputs(wildcards):
    """Track newly available or changed legacy files and validation records."""
    run = wildcards.run
    legacy_root = config["download"]["legacy_root"]
    if not legacy_root:
        return []
    legacy = Path(legacy_root)
    directory = legacy / "fastq_raw" / run
    inputs = [
        *sorted(directory.glob("*.fastq.gz")),
        directory / "validated.json",
        legacy / "status" / "download" / f"{run}.json",
    ]
    return [str(item) for item in inputs if item.is_file()]


def observe_owned_fastqs(wildcards):
    from download import cache_observation

    return cache_observation(path("download"), wildcards.run, path(f"work/validate/{wildcards.run}.json"))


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
