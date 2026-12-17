"""Flags on a caller summary (port of the served cowrd conventions; same rules).

  PROTEIN_ZSCORE_MIXCENTRED  z minus the gene's median z in the sample's TMT mix (served convention; +0.075 causal recall on the 10-plex fit).
  n_mixmates_also_outlier    for rows with |z| > 2: other samples of the same mix with |z| > 2 in the same gene and direction (cowrd mix_mates_flag.py).
  mixmate_shared             n_mixmates_also_outlier >= 2 (owner 2026-12-01: shown, never removed; 19 % of served calls).
  call_stable                for calls, when the summary has z intervals (PROTEIN_ZSCORE_q025 / _q975, PROTRIDER fitted with confidence intervals by
                             subsampling): false = fragile, the interval reaches |z| < 2 (served cowrd rule, attach_protein_call_stability.py);
                             missing intervals = not assessed (never 'stable'). PROTRIDER's own STABLE_CALL (called in >= 80 % of the
                             subsample fits) and PROTEIN_outlier_call_rate are kept as they are: a stricter reproducibility readout.
The classes of shared calls (variant / RNA / complex explained) need evidence SPARK does not hold; they are made downstream.
"""
from __future__ import annotations

import numpy as np
import pandas as pd


def flag(summary: pd.DataFrame, sheet: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    t = summary.copy()
    z = pd.to_numeric(t["PROTEIN_ZSCORE"], errors="coerce")
    mix = t["sampleID"].astype(str).map(sheet.set_index("sample_id")["mix"].astype(str)) if "mix" in sheet else pd.Series("all", index=t.index)
    t["PROTEIN_ZSCORE_MIXCENTRED"] = z - z.groupby([mix, t["proteinID"]]).transform("median")
    big = z.abs() > 2
    d = np.where(z < 0, "down", "up")
    g = t[big].assign(_m=mix[big], _d=d[big.to_numpy()]).groupby(["_m", "proteinID", "_d"]).sampleID.transform("nunique")
    t["n_mixmates_also_outlier"] = pd.Series(pd.NA, index=t.index, dtype="Int64")
    t.loc[big, "n_mixmates_also_outlier"] = (g - 1).astype(int)
    t["mixmate_shared"] = t.n_mixmates_also_outlier.ge(2).astype("boolean").where(big)
    call = t.get("PROTEIN_outlier", pd.Series(False, index=t.index)).astype(str).str.upper().eq("TRUE")
    if {"PROTEIN_ZSCORE_q025", "PROTEIN_ZSCORE_q975"} <= set(t.columns):
        lo, hi = (pd.to_numeric(t[c], errors="coerce") for c in ("PROTEIN_ZSCORE_q025", "PROTEIN_ZSCORE_q975"))
        fragile = np.where(z > 0, lo < 2, hi > -2)
        ok = call & lo.notna() & hi.notna()
        t["call_stable"] = pd.Series(~fragile, index=t.index).astype("boolean").where(ok)
    qc = {"calls": int(call.sum()), "calls_mixmate_shared": int((call & t.mixmate_shared.fillna(False)).sum()),
          "shared_share": round(float((call & t.mixmate_shared.fillna(False)).sum() / max(call.sum(), 1)), 4)}
    if "call_stable" in t:
        qc["calls_assessed"] = int(t.call_stable.notna().sum()); qc["calls_stable"] = int(t.call_stable.fillna(False).sum())
    if "STABLE_CALL" in t:
        qc["calls_stable_call_rate_0.8"] = int((call & t.STABLE_CALL.astype(str).str.upper().eq("TRUE")).sum())
    return t, qc
