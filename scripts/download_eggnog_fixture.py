"""Download eggNOG-mapper's small integration fixtures with pinned upstream blob IDs."""

import hashlib
import json
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def main():
    folder = ROOT / "demo/eggnog-test-data"
    folder.mkdir(exist_ok=True)
    manifest = []
    for entry in json.loads((ROOT / "demo/eggnog-fixture-sources.json").read_text()):
        url = "https://raw.githubusercontent.com/eggnogdb/eggnog-mapper/v2.1.15/" + entry["path"]
        path = folder / Path(entry["path"]).name
        if path.exists():
            data = path.read_bytes()
        else:
            with urllib.request.urlopen(url, timeout=120) as response:
                data = response.read()
        blob = hashlib.sha1(b"blob " + str(len(data)).encode() + b"\0" + data).hexdigest()
        if len(data) != entry["size"] or blob != entry["sha"]:
            raise ValueError(f"{path.name}: unexpected fixture. No file replaced.")
        if not path.exists():
            path.write_bytes(data)
        manifest.append(
            dict(
                path=entry["path"],
                url=url,
                sha256=hashlib.sha256(data).hexdigest(),
                git_blob_sha1=blob,
                size=len(data),
            )
        )
        print("Verified", path.name)
    (folder / "source-manifest.json").write_text(json.dumps(manifest, indent=2))


if __name__ == "__main__":
    main()
