"""Optional offline Qwen3-4B Q4_K_M weights. Verify the publisher's digest before use."""

import hashlib
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from time import sleep

import requests

ROOT = Path(__file__).resolve().parents[1] / ".local/models"
NAME = "Qwen3-4B-Q4_K_M.gguf"
URL = "https://www.modelscope.cn/models/Qwen/Qwen3-4B-GGUF/resolve/master/" + NAME
SHA = "7485fe6f11af29433bc51cab58009521f205840f5b4ae3a32fa7f92e8534fdf5"
SIZE, BLOCK = 2497280256, 8 * 1024**2


def part(i):
    lo = i * BLOCK
    hi = min(lo + BLOCK, SIZE) - 1
    path = ROOT / (NAME + f".{i}.part")
    if path.exists() and path.stat().st_size == hi - lo + 1:
        return path
    for attempt in range(5):
        try:
            r = requests.get(URL, headers={"Range": f"bytes={lo}-{hi}"}, timeout=(12, 80))
            r.raise_for_status()
            if (
                r.headers.get("Content-Range") != f"bytes {lo}-{hi}/{SIZE}"
                or len(r.content) != hi - lo + 1
            ):
                raise ValueError("Unexpected byte range")
            path.write_bytes(r.content)
            return path
        except (requests.RequestException, ValueError) as exc:
            if attempt == 4:
                raise RuntimeError(f"Block {i}: {type(exc).__name__}") from None
            sleep(2 + attempt)


if __name__ == "__main__":
    ROOT.mkdir(parents=True, exist_ok=True)
    target = ROOT / NAME
    if target.exists():
        with target.open("rb") as file:
            if hashlib.file_digest(file, "sha256").hexdigest() == SHA:
                print("Verified", NAME)
                raise SystemExit()
        raise SystemExit("Existing model differs from expected SHA256")
    with ThreadPoolExecutor(10) as pool:
        paths = list(pool.map(part, range((SIZE + BLOCK - 1) // BLOCK)))
    digest = hashlib.sha256()
    partial = target.with_suffix(".joining")
    with partial.open("wb") as file:
        for path in paths:
            data = path.read_bytes()
            file.write(data)
            digest.update(data)
    if digest.hexdigest() != SHA:
        raise SystemExit("Checksum mismatch")
    partial.replace(target)
    for path in paths:
        path.unlink()
    print(NAME, SHA)
