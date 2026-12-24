"""Fetch the upstream example on demand and check the frozen manifest before use."""

import hashlib
import json
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def main():
    folder = ROOT / "demo/ExampleData"
    folder.mkdir(parents=True, exist_ok=True)
    for entry in json.loads((ROOT / "demo/source-manifest.json").read_text()):
        path = folder / entry["name"]
        if path.exists():
            data = path.read_bytes()
        else:
            with urllib.request.urlopen(entry["url"], timeout=90) as response:
                data = response.read()
        if len(data) != entry["bytes"] or hashlib.sha256(data).hexdigest() != entry["sha256"]:
            raise ValueError(f"{path.name}: does not match the pinned example. No file replaced.")
        if not path.exists():
            path.write_bytes(data)
        print("Verified", path.name)


if __name__ == "__main__":
    main()
