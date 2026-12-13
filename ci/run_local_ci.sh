#!/usr/bin/env bash
# Local CI (GitHub Actions are off for this repo). Run before every release tag; paste the summary into the release notes.
# usage: ci/run_local_ci.sh [docker|apptainer|conda ...]   (default: docker)
set -euo pipefail
cd "$(dirname "$0")/.."
engines=("${@:-docker}")
export NFT_WORKDIR="${NFT_WORKDIR:-$PWD/.nf-test}"
step() { echo; echo "== $*"; }

step "pytest (library)";        python -m pytest -q
step "nf-core pipelines lint";  nf-core pipelines lint --dir .
for e in "${engines[@]}"; do
  [ "$e" = docker ] && { step "docker image"; docker build -q -f docker/Dockerfile -t ghcr.io/mityasmirnov/sparkprot:0.1.0dev . ; }
  step "nf-test modules + pipeline ($e)"; nf-test test modules/local tests/default.nf.test --profile "+$e"
done
echo; echo "== local CI passed: $(git rev-parse --short HEAD) on ${engines[*]}"
