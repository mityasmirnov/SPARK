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


def download(url: str, dest: Path, tries: int = 10) -> None:
    """Resumable download (HTTP Range), retried: release downloads can stop early on slow links."""
    part = dest.with_suffix(dest.suffix + ".part")
    for _ in range(tries):
        have = part.stat().st_size if part.exists() else 0
        req = urllib.request.Request(url, headers={"Range": f"bytes={have}-"} if have else {})
        try:
            with urllib.request.urlopen(req, timeout=120) as r:
                total = have + int(r.headers.get("Content-Length", 0))
                if have and r.status != 206:  # server ignored the range: start over
                    have = 0; part.unlink()
                with open(part, "ab") as f:
                    while chunk := r.read(1 << 20):
                        f.write(chunk)
            if part.stat().st_size >= total:
                part.rename(dest)
                return
        except OSError as e:
            print("  retry after:", e)
    raise RuntimeError(f"download of {url} did not complete")


def main() -> int:
    bad = 0
    for line in (DIR / "SHA256SUMS").read_text().splitlines():
        want, name = line.split()
        dest = DIR / name
        if not (dest.exists() and sha256(dest) == want):
            print("fetching", name)
            download(RELEASE + name, dest)
        ok = sha256(dest) == want
        print(name, "ok" if ok else "CHECKSUM MISMATCH")
        bad += not ok
    return bad


if __name__ == "__main__":
    sys.exit(main())
