"""Stop only OGs2GO's local listener and model, protecting active analyses."""

import json
import os
import signal
from pathlib import Path

root = Path.cwd()
for status in (root / "runs/web").glob("*/status.json"):
    if json.loads(status.read_text())["state"] in {"queued", "running"}:
        raise SystemExit("Active analysis; wait for completion before stopping the workbench.")
for item in Path("/proc").glob("[0-9]*"):
    try:
        if (item / "cwd").resolve() != root:
            continue
        args = (item / "cmdline").read_bytes().decode().split("\x00")
        if args[1:] == ["-m", "ogs2go", "web", ""] or (
            Path(args[0]).name == "llama-server"
            and "ogs2go-qwen3" in args
            and "18767" in args
        ):
            os.kill(int(item.name), signal.SIGTERM)
            print("Stopped", item.name)
    except (FileNotFoundError, PermissionError, ProcessLookupError, UnicodeDecodeError):
        continue
