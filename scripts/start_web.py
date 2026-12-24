"""Start the local workbench from Windows without holding a terminal open."""

import os
import shutil
import subprocess
import time
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
LOG = ROOT / "logs"


def alive(port, path):
    try:
        with urllib.request.urlopen("http://127.0.0.1:" + str(port) + path, timeout=2) as r:
            return r.status == 200
    except OSError:
        return False


def start(name, *args):
    path = LOG / (name + ".log")
    with path.open("ab") as log:
        return subprocess.Popen(
            [
                "wsl.exe",
                "-d",
                os.environ.get("OGS2GO_WSL_DISTRO", "OGs2GO-Ubuntu"),
                "--exec",
                "/bin/bash",
                "scripts/run_in_ogs2go.sh",
                *args,
            ],
            stdin=subprocess.DEVNULL,
            stdout=log,
            stderr=subprocess.STDOUT,
            cwd=ROOT,
            creationflags=subprocess.CREATE_NO_WINDOW,
        )


def main():
    LOG.mkdir(exist_ok=True)
    if not shutil.which("wsl.exe"):
        raise SystemExit("WSL required. See docs/web.md")
    url = "http://127.0.0.1:8765/"
    model = ROOT / ".local/models/Qwen3-4B-Q4_K_M.gguf"
    if model.is_file() and not alive(18767, "/health"):
        proc = start("local-model", "bash", "scripts/serve_model.sh")
        for _ in range(30):
            if alive(18767, "/health") or proc.poll() is not None:
                break
            time.sleep(0.4)
    if not alive(8765, "/api/projects"):
        proc = start("local-web", "python", "-m", "ogs2go", "web")
        for _ in range(25):
            if alive(8765, "/api/projects"):
                break
            if proc.poll() is not None:
                raise SystemExit("See logs/local-web.log")
            time.sleep(0.4)
    if not alive(8765, "/api/projects"):
        raise SystemExit("Service unavailable. See logs/local-web.log")
    print("OGs2GO running at", url)
    print("Local model ready:", alive(18767, "/health"))


if __name__ == "__main__":
    main()
