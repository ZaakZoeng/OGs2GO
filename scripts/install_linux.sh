#!/usr/bin/env bash
# Install a fresh environment only. Never replace a user's existing prefix.
set -euo pipefail
cd "$(dirname "$0")/.."
[[ "$(uname -s)" == Linux && "$(uname -m)" == x86_64 ]] || { echo 'Requires Linux x86_64.' >&2; exit 1; }
command -v conda >/dev/null || { echo 'A working Linux conda command is required.' >&2; exit 1; }
if conda env list | awk '$1 == "ogs2go" {found=1} END {exit !found}'; then
  echo 'ogs2go already exists. Activate it and follow the upgrade steps in docs/environment-setup.md.' >&2
  exit 1
fi
conda create -y -n ogs2go --file environment/conda-linux-64.explicit.txt
conda run --no-capture-output -n ogs2go python -m pip install --no-deps --no-build-isolation -e .
conda run --no-capture-output -n ogs2go python -m ogs2go doctor
