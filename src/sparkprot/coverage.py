"""Coverage and missingness per plex (or run block) and the dependence on the number of samples.

Detection levels: a protein is analysable at d70 / d50 / d30 when it is quantified in at least 70 / 50 / 30 % of the samples
(PROTRIDER max_allowed_NAs_per_protein 0.3 / 0.5 / 0.7; d70 is the default).
  levels      per group (each plex, or each mix / run block, and all samples): samples, proteins analysable at each level, missing share among
              the analysable proteins, overall missing share.
  mechanism   TMT (a mix column): every missing cell is 'mix-wide' (no channel of the mix has the protein) or 'channel-specific' (other channels of
              the mix have it). Proteins lost to the peptide rule are not told apart here.
  curve       proteins analysable at each level when only N samples are measured: N on a grid up to the group size, `draws` random subsets per N
              (median and 5-95 % range), per group and overall.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from .schema import label

LEVELS = (("d70", 0.7), ("d50", 0.5), ("d30", 0.3))


def by_label(sheet: pd.DataFrame, samples) -> tuple[str | None, pd.Series | None]:
    """The first of plex, batch_run, mix that these samples have, and their labels."""
    for c in ("plex", "batch_run", "mix"):
        v = label(sheet, c, samples)
        if v.notna().any():
            return c, v
    return None, None


def levels(M: pd.DataFrame, group: pd.Series | None = None) -> pd.DataFrame:
    Q = M.notna()
    groups = [("all", list(M.columns))] + ([(str(g), list(ix)) for g, ix in group.reindex(M.columns).groupby(group.reindex(M.columns)).groups.items()] if group is not None else [])
    rows = []
    for g, cols in groups:
        q = Q[cols]; det = q.mean(axis=1)
        r = {"group": g, "samples": len(cols), "proteins_total": int((q.any(axis=1)).sum()), "missing_share": round(float(1 - q.to_numpy().mean()), 4)}
        for name, s in LEVELS:
            a = det >= s
            r[f"proteins_{name}"] = int(a.sum()); r[f"missing_share_{name}"] = round(float(1 - q[a].to_numpy().mean()), 4) if a.any() else None
        rows.append(r)
    return pd.DataFrame(rows)


def mechanism(M: pd.DataFrame, mix: pd.Series) -> pd.DataFrame:
    miss = M.isna().to_numpy(); n = int(miss.sum())
    mixwide = np.zeros_like(miss)
    m = mix.reindex(M.columns)
    for g in m.dropna().unique():                      # a sample without a mix has no other channel: its missing cells count as channel-specific
        ii = np.where((m == g).to_numpy())[0]
        mixwide[:, ii] = miss[:, ii].all(axis=1)[:, None]
    chan = miss & ~mixwide
    return pd.DataFrame([{"mechanism": "mix-wide (no channel of the mix has the protein)", "cells": int(mixwide.sum()), "share_of_missing": round(float(mixwide.sum() / max(n, 1)), 4)},
                         {"mechanism": "channel-specific (other channels of the mix have it)", "cells": int(chan.sum()), "share_of_missing": round(float(chan.sum() / max(n, 1)), 4)}])


def curve(M: pd.DataFrame, group: pd.Series | None = None, draws: int = 20, seed: int = 0) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    Q = M.notna().to_numpy()
    groups = [("all", np.arange(M.shape[1]))]
    if group is not None:
        g = group.reindex(M.columns)
        groups += [(str(k), np.where((g == k).to_numpy())[0]) for k in sorted(g.dropna().unique())]
    rows = []
    for name, idx in groups:
        n = len(idx)
        grid = sorted({x for x in (5, 10, 20, 30, 50, 75, 100, 150, 200, 300, 500, 750, 1000, 1500, 2000) if x < n} | {n})
        for N in grid:
            reps = 1 if N == n else draws
            vals = {lv: [] for lv, _ in LEVELS}
            for _ in range(reps):
                sub = Q[:, rng.choice(idx, N, replace=False)].mean(axis=1)
                for lv, s in LEVELS:
                    vals[lv].append(int((sub >= s).sum()))
            for lv, _ in LEVELS:
                v = np.array(vals[lv])
                rows.append({"group": name, "level": lv, "N": N, "draws": reps, "proteins_median": float(np.median(v)),
                             "proteins_p05": float(np.percentile(v, 5)), "proteins_p95": float(np.percentile(v, 95))})
    return pd.DataFrame(rows)
