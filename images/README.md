# Workflow graph

[rulegraph.svg](rulegraph.svg) shows the native rule graph emitted by Snakemake
after running the synthetic SE, PE and PE-with-orphan fixtures. Every rule and
dependency in [rulegraph.dot](rulegraph.dot) is retained. Colors distinguish
retrieval, screening, analysis and reporting; dashed edges mark software or
reference prerequisites. Rule identifiers appear below the readable labels.

This is a graph of rule types, not individual jobs. Checkpoints expand the job
DAG as validated layouts and eligible project members become available.

## Render

The renderer uses Python's standard library and the Graphviz `dot` executable.
Graphviz is only needed to regenerate this documentation image, not to run the
analysis. The committed image was rendered with Graphviz 14.1.3.

```bash
python images/render_rulegraph.py
```

## Refresh from the workflow

With the controller environment and pytest installed, run from the repository
root. The temporary fixture uses small synthetic reads and command doubles;
it does not download public data or run a biological analysis.

```bash
python - <<'PY'
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path('.test').resolve()))
from test_workflow import Workflow

with tempfile.TemporaryDirectory(prefix='amplicon-rulegraph-') as directory:
    fixture = Workflow(Path(directory))
    fixture.rows([
        ('SRR101', 'PRJNA100', 'SINGLE'),
        ('SRR102', 'PRJNA100', 'PAIRED'),
        ('SRR103', 'PRJNA200', 'PAIRED'),
    ])
    fixture.run()
    targets = sorted(map(str, (fixture.results / 'work/file-qc').glob('*/*.json')))
    targets += sorted(map(str, (fixture.results / 'analysis').glob('*/*/status.json')))
    graph = subprocess.run(
        fixture.command('--rerun-triggers', 'mtime', '--rulegraph', 'dot', '--', 'all', *targets),
        env=fixture.env, capture_output=True, text=True, check=True,
    )
    Path('images/rulegraph.dot').write_text(graph.stdout)
PY
python images/render_rulegraph.py
```
