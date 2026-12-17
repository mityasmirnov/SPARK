"""Flags on a caller summary (port of the served cowrd conventions; same rules).

  PROTEIN_ZSCORE_MIXCENTRED  z minus the gene's median z in the sample's TMT mix (served convention; +0.075 causal recall on the 10-plex fit).
  n_mixmates_also_outlier    for rows with |z| > 2: other samples of the same mix with |z| > 2 in the same gene and direction (cowrd mix_mates_flag.py).
  mixmate_shared             n_mixmates_also_outlier >= 2 (owner 2026-12-01: shown, never removed; 19 % of served calls).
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
    qc = {"calls": int(call.sum()), "calls_mixmate_shared": int((call & t.mixmate_shared.fillna(False)).sum()),
          "shared_share": round(float((call & t.mixmate_shared.fillna(False)).sum() / max(call.sum(), 1)), 4)}
    return t, qc
