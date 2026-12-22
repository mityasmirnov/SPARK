#!/usr/bin/env bash
# Pin the conda environments of the sparkprot modules to the current commit (run after committing a change in src/; commit the result).
set -euo pipefail
cd "$(dirname "$0")/.."
git diff --quiet HEAD -- src pyproject.toml || { echo "commit src/ first"; exit 1; }
h=$(git rev-parse HEAD)
sed -i -E "s/SPARK@[0-9a-f]{40}/SPARK@$h/" $(grep -rlE 'SPARK@[0-9a-f]{40}' modules/local --include=environment.yml)
echo "pinned $h"
