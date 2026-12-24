#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
if [[ -n "${OGS2GO_LLAMA_SERVER:-}" ]]; then
  server="$OGS2GO_LLAMA_SERVER"
elif [[ -n "${CONDA_PREFIX:-}" && -x "$(dirname "$CONDA_PREFIX")/ogs2go-llm/bin/llama-server" ]]; then
  server="$(dirname "$CONDA_PREFIX")/ogs2go-llm/bin/llama-server"
else
  server=llama-server
fi
exec "$server" --host 127.0.0.1 --port 18767 \
  -m .local/models/Qwen3-4B-Q4_K_M.gguf -a ogs2go-qwen3 --no-webui \
  --reasoning off --threads 8 -c 6144 --parallel 1
