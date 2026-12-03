"""Build signed BioProject and library layout plans."""

import hashlib
import json
from pathlib import Path

from common import read_json, write_json


def plan_project(project, runs, assets):
    decisions = sorted(map(read_json, runs), key=lambda item: item["run_accession"])
    method = {
        key: value for key, value in read_json(assets).items()
        if key not in {"source", "reference", "reference_stat"}
    }
    deferred = sorted(item["run_accession"] for item in decisions if item["status"] == "PENDING")
    groups = {}
    for layout in ("PE", "SE"):
        members = [
            {
                "run_accession": item["run_accession"],
                "actual_layout": item["actual_layout"],
                "reported_layout": item["reported_layout"],
                "pairing_reason": item.get("pairing_reason", ""),
                "files": [{**file, "original_role": file.get("original_role", file["role"]),
                           "role": "SE" if layout == "SE" else file["role"]}
                          for file in item["files"] if file["role"] in item["selected_roles"]],
            }
            for item in decisions
            if item["status"] == "PASS" and item["effective_layout"] == layout
        ]
        if not members or deferred:
            continue
        group = f"{project}__{layout}"
        identity = {
            "analysis_group": group,
            "method": method,
            "members": [
                (member["run_accession"], sorted(
                    (file["role"], file["sha256"]) for file in member["files"]
                ))
                for member in members
            ],
        }
        signature = hashlib.sha256(
            json.dumps(identity, sort_keys=True, separators=(",", ":")).encode()
        ).hexdigest()
        groups[layout] = {
            "bioproject": project, "analysis_group": group, "layout": layout,
            "signature": signature, "members": members, "method": method,
        }
    return {"bioproject": project, "groups": groups, "pending_runs": deferred}


if "snakemake" in globals():
    log = Path(snakemake.log[0])
    log.parent.mkdir(parents=True, exist_ok=True)
    if snakemake.rule == "plan_project":
        result = plan_project(snakemake.wildcards.project, snakemake.input.runs, snakemake.input.assets)
        log.write_text(f"Planned {len(result['groups'])} groups\n", encoding="utf-8")
    else:
        result = read_json(snakemake.input.plan)
        result["analyses"] = list(map(read_json, snakemake.input.analyses))
        log.write_text(f"Recorded {len(result['analyses'])} groups\n", encoding="utf-8")
    write_json(snakemake.output[0], result)
