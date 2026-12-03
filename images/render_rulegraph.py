#!/usr/bin/env python3
"""Style a native Snakemake DOT rule graph without changing its dependencies."""

import argparse
import re
import subprocess
from pathlib import Path
from xml.sax.saxutils import escape


HERE = Path(__file__).resolve().parent
LABELS = {
    "prepare_metadata": "Resolve ENA metadata",
    "retrieve_sra": "Retrieve SRA",
    "convert_fastq": "Convert FASTQ",
    "validate_fastq": "Validate reads & layout",
    "fastqc": "Screen adapter content",
    "pimento_version": "PIMENTO version",
    "pimento_std": "Standard primers",
    "pimento_atp": "End conservation",
    "pimento_auto": "Infer primer candidates",
    "decide_file": "File QC decision",
    "decide_run": "Run QC decision",
    "samba_assets": "saMBA & reference",
    "plan_project": "Plan project groups",
    "samba_analysis": "Run saMBA -a",
    "collect_project": "Collect group outcomes",
    "summarize_qc": "QC reports",
    "summarize_analysis": "Analysis reports",
    "multiqc": "MultiQC report",
    "all": "Workflow complete",
}
STAGES = {
    "retrieval": ({"prepare_metadata", "retrieve_sra", "convert_fastq", "validate_fastq"}, "#edf6fc", "#3682ae"),
    "screening": ({"fastqc", "pimento_version", "pimento_std", "pimento_atp", "pimento_auto", "decide_file", "decide_run"}, "#eaf6f2", "#278674"),
    "analysis": ({"samba_assets", "plan_project", "samba_analysis", "collect_project"}, "#fff6e8", "#b27c27"),
}


def style(source):
    nodes = dict(re.findall(r'^\s*(\d+)\s*\[label\s*=\s*"([^"]+)"', source, re.M))
    edges = re.findall(r'^\s*(\d+)\s*->\s*(\d+)\s*;?\s*$', source, re.M)
    if not nodes or not edges or any(a not in nodes or b not in nodes for a, b in edges):
        raise ValueError("Expected the numeric nodes and edges of a Snakemake DOT rule graph")
    lines = [
        'digraph snakemake_dag {',
        'graph [bgcolor="#ffffff", pad="0.24", margin=0, ranksep="0.27", nodesep="0.25", splines=polyline, outputorder=edgesfirst];',
        'node [shape=box, style="rounded,filled", fontname="Arial", fontcolor="#18313c", fontsize=12, penwidth=1.05, margin="0.16,0.10", width=1.80, height=0.50];',
        'edge [color="#90a4ac", penwidth=1.05, arrowsize=0.58];',
    ]
    for identifier, name in nodes.items():
        fill, stroke = "#f3f5f7", "#82949e"
        for names, stage_fill, stage_stroke in STAGES.values():
            if name in names:
                fill, stroke = stage_fill, stage_stroke
        title = escape(LABELS.get(name, name.replace("_", " ")))
        label = f'<<B>{title}</B><BR/><FONT FACE="Courier New" POINT-SIZE="9" COLOR="#516873">{escape(name)}</FONT>>'
        lines.append(f'{identifier} [label={label}, fillcolor="{fill}", color="{stroke}"];')
    for start, end in edges:
        # Asset/version dependencies remain visible, but are quieter than data flow.
        attrs = ' [style=dashed, color="#bac5ca", penwidth=0.85]' if nodes[start] in {"samba_assets", "pimento_version"} else ''
        lines.append(f'{start} -> {end}{attrs};')
    lines.append('}')
    return "\n".join(lines) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=HERE / "rulegraph.dot")
    parser.add_argument("--output", type=Path, default=HERE / "rulegraph.svg")
    parser.add_argument("--dot", default="dot", help="Graphviz dot executable")
    parser.add_argument("--title", default="Amplicon workflow: native Snakemake rule graph")
    parser.add_argument("--style-only", action="store_true", help="Write styled DOT instead of SVG")
    args = parser.parse_args()
    styled = style(args.source.read_text())
    if args.style_only:
        args.output.write_text(styled)
        return
    result = subprocess.run([args.dot, "-Tsvg"], input=styled, text=True, capture_output=True, check=True)
    svg = result.stdout
    svg = re.sub(r'<title>.*?</title>', lambda match: f'<title>{escape(args.title)}</title>', svg, count=1)
    svg = svg.replace('<svg ', '<svg role="img" ', 1)
    args.output.write_text(svg)


if __name__ == "__main__":
    main()
