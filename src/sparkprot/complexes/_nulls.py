"""R-01 / DC-04: missing ≠ normal — never coerce absence to 0."""

from __future__ import annotations

import math
from typing import Any

MISSING_TOKENS = frozenset(
    {
        "",
        "na",
        "nan",
        "null",
        "none",
        "n/a",
        ".",
        "-",
        "na_real_",
        "nan_real_",
    }
)


def is_missing(value: Any) -> bool:
    if value is None:
        return True
    if isinstance(value, float) and (math.isnan(value) or math.isinf(value)):
        return True
    if isinstance(value, str):
        return value.strip().lower() in MISSING_TOKENS
    return False


def parse_float_or_null(value: Any) -> float | None:
    """Parse a float; empty / NA / NaN → None. Never returns 0 for missing input."""
    if is_missing(value):
        return None
    if isinstance(value, bool):
        raise ValueError("boolean is not a numeric measurement")
    if isinstance(value, (int, float)):
        f = float(value)
        if math.isnan(f) or math.isinf(f):
            return None
        return f
    text = str(value).strip()
    if text.lower() in MISSING_TOKENS:
        return None
    try:
        f = float(text)
    except ValueError as exc:
        raise ValueError(f"cannot parse float from {value!r}") from exc
    if math.isnan(f) or math.isinf(f):
        return None
    return f


def parse_optional_str(value: Any) -> str | None:
    if is_missing(value):
        return None
    text = str(value).strip()
    return text if text else None


def parse_bool_or_null(value: Any) -> bool | None:
    if is_missing(value):
        return None
    if isinstance(value, bool):
        return value
    text = str(value).strip().lower()
    if text in {"1", "true", "t", "yes", "y"}:
        return True
    if text in {"0", "false", "f", "no", "n"}:
        return False
    raise ValueError(f"cannot parse bool from {value!r}")


def assert_null_not_zero(rows: list[dict[str, Any]], fields: tuple[str, ...]) -> None:
    for i, row in enumerate(rows):
        for field in fields:
            if field not in row:
                continue
            v = row[field]
            if v is None:
                continue
            if isinstance(v, float) and math.isnan(v):
                raise AssertionError(f"row {i} field {field}: NaN forbidden (use null)")
