#!/usr/bin/env bash
set -euo pipefail
root="$(cd -- "$(dirname -- "$0")/.." && pwd)"
cd "$root"
if [[ "${CONDA_DEFAULT_ENV:-}" != ogs2go ]]; then
  for base in "${OGS2GO_CONDA_ROOT:-}" "$HOME/miniconda3" "$HOME/miniforge3" "$HOME/anaconda3" /opt/conda /opt/ogs2go/manager; do
    if [[ -f "$base/etc/profile.d/conda.sh" ]]; then
      if [[ "$base" == /opt/ogs2go/manager && -d /opt/ogs2go/envs/ogs2go ]]; then
        export CONDA_ENVS_PATH=/opt/ogs2go/envs
      fi
      source "$base/etc/profile.d/conda.sh"
      break
    fi
  done
  if ! command -v conda >/dev/null; then
    echo 'Set OGS2GO_CONDA_ROOT to the Linux Conda prefix or run from an activated shell.' >&2
    exit 1
  fi
  conda activate ogs2go
fi
if (( $# == 0 )); then
  exec bash --rcfile "$root/scripts/ogs2go.bashrc" -i
fi
exec "$@"
