#!/usr/bin/env bash
set -euo pipefail
repo=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
exec "${AMPLICON_CONTROLLER_PYTHON:-python3}" "$repo/workflow/scripts/batch.py" "$@"
