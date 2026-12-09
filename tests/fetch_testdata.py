"""Fetch the large test files (GitHub release assets) and verify their sha256 against tests/data/paper_tmt10/SHA256SUMS.

    python tests/fetch_testdata.py            # downloads into tests/data/paper_tmt10/ (skips files already present and correct)
"""
import hashlib
import sys
import urllib.request
from pathlib import Path

RELEASE = "https://github.com/mityasmirnov/SPARK/releases/download/v0.1.0-testdata/"
DIR = Path(__file__).resolve().parent / "data" / "paper_tmt10"


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> int:
    bad = 0
    for line in (DIR / "SHA256SUMS").read_text().splitlines():
        want, name = line.split()
        dest = DIR / name
        if not (dest.exists() and sha256(dest) == want):
            print("fetching", name)
            urllib.request.urlretrieve(RELEASE + name, dest)
        ok = sha256(dest) == want
        print(name, "ok" if ok else "CHECKSUM MISMATCH")
        bad += not ok
    return bad


if __name__ == "__main__":
    sys.exit(main())
