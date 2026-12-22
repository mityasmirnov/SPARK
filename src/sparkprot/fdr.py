"""Multiple-testing adjustment used by every caller: Benjamini-Hochberg / -Yekutieli over the finite p-values, missing values stay missing."""
from __future__ import annotations

import numpy as np
from scipy.stats import false_discovery_control


def adjust(p, method: str = "bh") -> np.ndarray:
    p = np.asarray(p, dtype=float)
    out = np.full(p.shape, np.nan)
    ok = np.isfinite(p)
    if ok.any():
        out[ok] = false_discovery_control(p[ok], method=method)
    return out


def adjust_within(p, group, method: str = "bh") -> np.ndarray:
    """adjust() separately inside every group (e.g. all genes of one sample)."""
    p, group = np.asarray(p, dtype=float), np.asarray(group)
    out = np.full(p.shape, np.nan)
    order = np.argsort(group, kind="stable")
    for idx in np.split(order, np.flatnonzero(group[order][1:] != group[order][:-1]) + 1):
        out[idx] = adjust(p[idx], method)
    return out
