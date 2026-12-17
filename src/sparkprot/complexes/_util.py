"""Small helpers for sparkprot.complexes (replace cowrd's pipelines.common provenance helper)."""
from __future__ import annotations

import datetime as _dt
import json
import csv
import gzip
from pathlib import Path
from typing import Any, Iterator, TextIO

from ._nulls import is_missing


def stamp_output(path, **fields) -> Path:
    """Write <path>.provenance.json next to an output: the given fields plus a UTC timestamp."""
    p = Path(path)
    side = p.with_name(p.name + ".provenance.json")
    side.write_text(json.dumps({**{k: v for k, v in fields.items() if v is not None}, "written_utc": _dt.datetime.now(_dt.timezone.utc).isoformat(timespec="seconds")}, indent=1) + "\n")
    return side


# delimited-table reader (from cowrd pipelines/common/tsv.py)
def open_text(path: Path | str) -> TextIO:
    """Open a text table; ``.gz`` is decompressed on the fly."""
    p = Path(path)
    if not p.is_file():
        raise FileNotFoundError(p)
    if p.name.endswith(".gz") or p.suffix == ".gz":
        return gzip.open(p, mode="rt", encoding="utf-8", newline="")  # type: ignore[return-value]
    return p.open(newline="", encoding="utf-8")


def detect_delimiter(path: Path | str, sample_bytes: int = 4096) -> str:
    """Sniff delimiter from the first ``sample_bytes`` of decompressed text."""
    p = Path(path)
    with open_text(p) as fh:
        text = fh.read(sample_bytes)
    try:
        dialect = csv.Sniffer().sniff(text, delimiters="\t,;")
        return dialect.delimiter
    except csv.Error:
        if text.count("\t") >= text.count(","):
            return "\t"
        return ","


def _normalize_row(headers: list[str], raw: dict[str, Any]) -> dict[str, Any]:
    row: dict[str, Any] = {}
    for h in headers:
        cell = raw.get(h)
        if cell is None or is_missing(cell):
            row[h] = None
        else:
            row[h] = cell.strip() if isinstance(cell, str) else cell
    return row


def iter_delimited_rows(
    path: Path | str,
) -> Iterator[tuple[list[str], dict[str, Any]]]:
    """Yield ``(headers, row)`` without loading the table into memory (R-01)."""
    p = Path(path)
    if not p.is_file():
        raise FileNotFoundError(p)
    delim = detect_delimiter(p)
    with open_text(p) as fh:
        reader = csv.DictReader(fh, delimiter=delim)
        if reader.fieldnames is None:
            raise ValueError(f"no header in {p}")
        headers = [h.strip() for h in reader.fieldnames]
        # Re-key DictReader fieldnames to stripped headers for stable lookups.
        reader.fieldnames = headers
        for raw in reader:
            yield headers, _normalize_row(headers, raw)


def read_delimited_table(path: Path | str) -> tuple[list[str], list[dict[str, Any]]]:
    """Read CSV/TSV into memory; empty / NA cells → None (R-01)."""
    headers: list[str] | None = None
    rows: list[dict[str, Any]] = []
    for hdrs, row in iter_delimited_rows(path):
        if headers is None:
            headers = hdrs
        rows.append(row)
    if headers is None:
        # Empty file with header only — re-open to get headers.
        p = Path(path)
        delim = detect_delimiter(p)
        with open_text(p) as fh:
            reader = csv.DictReader(fh, delimiter=delim)
            if reader.fieldnames is None:
                raise ValueError(f"no header in {p}")
            headers = [h.strip() for h in reader.fieldnames]
    return headers, rows


def first_header(headers: list[str], aliases: tuple[str, ...]) -> str | None:
    present = {h.lower(): h for h in headers}
    for alias in aliases:
        if alias.lower() in present:
            return present[alias.lower()]
    return None
