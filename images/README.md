# Native workflow graphs

Both diagrams are generated from the real Snakemake rules after completing the corresponding synthetic integration tests. The renderer changes labels, colors and layout only; every node and dependency emitted by Snakemake is retained.

| Input mode | Native DOT | Rendered graph | Rules / dependencies |
| --- | --- | --- | --- |
| SRA accession input | [rulegraph.dot](rulegraph.dot) | [rulegraph.svg](rulegraph.svg) | 19 / 39 |
| Local FASTQ input | [rulegraph-local.dot](rulegraph-local.dot) | [rulegraph-local.svg](rulegraph-local.svg) | 17 / 35 |

Both graphs include the shared ordinary `prepare_metadata` rule. Metadata is prepared in a separate native invocation before the analysis DAG is built. The local-input graph contains neither `retrieve_sra` nor `convert_fastq`. It reaches the shared FASTQ validation rule directly. These are graphs of rule types, not individual jobs; only the project planning checkpoint expands the analysis branches when eligible group members become known. Run and file preprocessing dependencies are fixed before execution.

The ordinary `pimento_auto` rule is a diagnostic branch after file QC. Its outputs are dependencies of the QC and analysis reports only; Run QC, project planning and saMBA do not wait for AUTO.

Colors distinguish metadata/input handling, screening, analysis and reporting. Dashed edges are software or reference prerequisites. Readable labels retain the exact rule identifiers underneath. [banner.svg](banner.svg) is a typographic overview, not a dependency graph.

## Render existing DOT files

The renderer uses Python's standard library and Graphviz. Graphviz is needed only to regenerate the documentation images, not to run the analysis. The committed SVG files were rendered with Graphviz 14.1.3 through its Viz.js/Emscripten build.

```bash
python images/render_rulegraph.py \
  --title 'SRA accession input: native Snakemake rule graph'
python images/render_rulegraph.py \
  --source images/rulegraph-local.dot --output images/rulegraph-local.svg \
  --title 'Local FASTQ input: native Snakemake rule graph'
```

Use `--dot /path/to/dot` when the Graphviz executable is outside `PATH`. `--style-only --output styled.dot` produces the intermediate styled DOT for another Graphviz interface.

## Refresh from the workflow

Run from the repository root with the controller environment and pytest installed. The same integration tests used by CI create small synthetic reads, cached synthetic metadata and deterministic command fixtures. They neither retrieve public sequence data nor run a biological analysis.

```bash
python - <<'PY'
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path('.test').resolve()))
from test_workflow import (
    Workflow,
    test_qc_and_analysis_branching,
    test_local_r1_as_se_and_read_only_resume,
)

cases = [
    ('rulegraph', test_qc_and_analysis_branching),
    ('rulegraph-local', test_local_r1_as_se_and_read_only_resume),
]
with tempfile.TemporaryDirectory(prefix='amplicon-rulegraphs-') as temporary:
    for name, exercise in cases:
        directory = Path(temporary) / name
        directory.mkdir()
        fixture = Workflow(directory)
        exercise(fixture)
        # Explicit completed targets resolve every checkpoint branch for display.
        targets = sorted(map(str, (fixture.results / 'work/file-qc').glob('*/*.json')))
        targets += sorted(map(str, (fixture.results / 'analysis').glob('*/*/status.json')))
        graph = subprocess.run(
            fixture.command('--rulegraph', 'dot', '--', 'all', *targets),
            env=fixture.env, capture_output=True, text=True, check=True,
        ).stdout
        assert graph.startswith('digraph snakemake_dag')
        assert 'prepare_metadata' in graph
        if name == 'rulegraph-local':
            assert 'retrieve_sra' not in graph and 'convert_fastq' not in graph
        Path('images', name + '.dot').write_text(graph.rstrip() + '\n')
PY
```

Then render both DOT files using the commands above. The synthetic tests establish graph construction and branch handling; they do not establish real-data accuracy or compute performance.
