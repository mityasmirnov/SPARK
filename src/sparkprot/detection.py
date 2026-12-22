"""Detection counts: is a protein detected in a sample, and in x of n samples of its TMT mix, its plex and the cohort; detection tiers.

A protein lists every tier it passes, not one flag; x of n is given overall and per plex.
Tier = detected share over the fit's samples, as PROTRIDER's max_allowed_NAs_per_protein = 1 - share.
"""
from __future__ import annotations

import pandas as pd

from .schema import label

TIERS = (0.3, 0.5, 0.7)


def tiers(M: pd.DataFrame, levels=TIERS) -> pd.DataFrame:
    """Per gene: n_detected, n_samples, detected_frac, detection_tiers ("d30,d50,d70" passed) and the highest tier."""
    d = M.notna()
    frac = d.mean(axis=1)
    passed = pd.DataFrame({f"d{round(t * 100)}": frac >= t for t in levels})
    return pd.DataFrame({"n_detected": d.sum(axis=1), "n_samples": M.shape[1], "detected_frac": frac,
                         "detection_tiers": passed.apply(lambda r: ",".join(r.index[r]), axis=1),
                         "highest_tier": passed.apply(lambda r: r.index[r][-1] if r.any() else "", axis=1)})


def by_group(M: pd.DataFrame, group: pd.Series) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Per (gene, sample): detected count and size of the sample's group (mix or plex), the sample itself included."""
    g = group.reindex(M.columns)
    d = M.notna().astype(int)
    n_det = d.T.groupby(g.to_numpy()).transform("sum").T                 # samples without a label belong to no group: missing
    n_tot = pd.DataFrame(g.map(g.value_counts()).to_numpy()[None, :].repeat(len(M), 0), index=M.index, columns=M.columns)
    return n_det, n_tot


def cell_table(M: pd.DataFrame, samples: pd.DataFrame) -> pd.DataFrame:
    """Long table, one row per (gene, sample): detected, x of n in the mix, plex (if given) and cohort."""
    out = M.notna().rename_axis(index="gene", columns="sample_id").stack(future_stack=True).rename("detected").to_frame()
    for key in ("mix", "plex"):
        g = label(samples, key, M.columns)
        if g.notna().any():
            nd, nt = by_group(M, g)
            out[f"n_detected_{key}"] = nd.stack(future_stack=True).to_numpy()
            out[f"n_samples_{key}"] = nt.stack(future_stack=True).to_numpy()
    t = tiers(M)
    out = out.join(t, on="gene")
    return out.reset_index()
