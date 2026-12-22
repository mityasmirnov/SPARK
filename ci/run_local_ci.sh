#!/usr/bin/env bash
# Local CI (GitHub Actions are off for this repo). Run before every release tag; paste the summary into the release notes.
# usage: ci/run_local_ci.sh [docker|apptainer|conda ...]   (default: docker)
set -euo pipefail
cd "$(dirname "$0")/.."
engines=("${@:-docker}")
export NFT_WORKDIR="${NFT_WORKDIR:-$PWD/.nf-test}"
step() { echo; echo "== $*"; }

one() { [ "$(wc -l <<<"$1")" = 1 ] && [ -n "$1" ] || { echo "expected exactly one $2 in modules/local, found:"; echo "$1"; exit 1; }; }

step "module pins"
image=$(grep -rhoE 'ghcr.io/mityasmirnov/sparkprot:[^"]+' modules/local --include=main.nf | sort -u); one "$image" "sparkprot image"
pin=$(grep -rhoE 'SPARK@[0-9a-f]{40}' modules/local --include=environment.yml | sort -u); one "$pin" "conda pin"
# conda installs the library from the pinned commit: it must be the library that is tested here
git diff --quiet "${pin#SPARK@}" -- src pyproject.toml || { echo "src/ differs from the conda pin ${pin#SPARK@}: commit, then ci/pin_conda.sh"; exit 1; }
echo "$image, conda ${pin#SPARK@}"

step "pytest (library)";        python -m pytest -q
step "nf-core pipelines lint";  nf-core pipelines lint --dir .
for e in "${engines[@]}"; do
  [ "$e" = docker ] && { step "docker image $image"; docker build -q -f docker/Dockerfile -t "$image" . ; }
  step "nf-test modules + pipeline ($e)"; nf-test test modules/local tests/default.nf.test --profile "+$e"
done
echo; echo "== local CI passed: $(git rev-parse --short HEAD) on ${engines[*]}"
