"""MNAR (missing not at random) class per (gene, sample), with a readable reason.

Rule "R1 or R4" of 2026-10-28 (cowrd CHECKED_LEDGER; Scripts/proteomics/mnar_rules_v2.py; classes as Scripts/proteomics/mnar_v13.py), with R4 on the
MIX median, decided by analysis 2026-12-09 (cowrd register A-2026-12-09-28, docs/projects/spark/MNAR_FOLD_RULE_2026-12-09.md: on 297 solved causal pairs the
mix version flags 9.1 % of causal pairs at 0.03 % background (5 flags per control proteome), the cohort-median version 14.5 % at 1.64 % (180 per control);
the cohort version mostly flags proteins that are low in a whole mix, i.e. the mix-mate artefact):
  absent_mates_detect  not detected, >= 3 mix-mates, >= half of them detect it (R1)
  near_absent          detected, >= 8-fold (3 log2) below the median of the mix-mates that detect it (>= 3 such mates),
                       on per-sample median-centred log2 values (R4, mix version)
  batch_floor          not detected, >= 3 mates, fewer than half detect it (a detection floor of the mix, not sample-specific)
  few_mates            not detected, < 3 mates (not testable)
  never_seen           not detected in any sample
  detected             otherwise
Mates = the other samples of the sample's mix; an optional `family` column in the sheet leaves relatives out (as cowrd does).
"""
from __future__ import annotations

import numpy as np
import pandas as pd

MIN_MATES, SHARE, FOLD_LOG2 = 3, 0.5, 3.0


def classify(M: pd.DataFrame, samples: pd.DataFrame) -> pd.DataFrame:
    """M = genes x samples intensity (NaN = not detected). Long table: gene, sample_id, mnar_class, mnar_flag, mnar_reason."""
    s = samples.set_index("sample_id").reindex(M.columns)
    mix = s["mix"].astype(str).to_numpy()
    fam = s["family"].astype(str).to_numpy() if "family" in s else np.array([f"_{i}" for i in range(len(s))])
    D = M.notna().to_numpy()
    X = np.log2(M.to_numpy(float))
    Xc = X - np.nanmedian(X, axis=0)[None, :]
    n_all = D.sum(axis=1)
    cls = np.full(D.shape, "detected", dtype=object)
    reason = np.full(D.shape, "", dtype=object)
    for j in range(D.shape[1]):
        mates = (mix == mix[j]) & (fam != fam[j])
        mates[j] = False
        nm = int(mates.sum())
        nd = D[:, mates].sum(axis=1)
        miss = ~D[:, j]
        coh = (n_all - D[:, j]) / max(D.shape[1] - 1, 1)
        for i in np.where(miss)[0]:
            if n_all[i] == 0:
                cls[i, j] = "never_seen"
            elif nm < MIN_MATES:
                cls[i, j], reason[i, j] = "few_mates", f"not detected; only {nm} mix-mates (needs {MIN_MATES})"
            elif nd[i] >= SHARE * nm:
                cls[i, j] = "absent_mates_detect"
                reason[i, j] = f"absent here; detected in {nd[i]} of {nm} mix-mates and {coh[i]:.0%} of the cohort"
            else:
                cls[i, j], reason[i, j] = "batch_floor", f"not detected; also missing in {nm - nd[i]} of {nm} mix-mates (detection floor of the mix)"
        if nm >= MIN_MATES:
            with np.errstate(all="ignore"):
                mmed = np.nanmedian(np.where(D[:, mates], Xc[:, mates], np.nan), axis=1)
            low = D[:, j] & (nd >= MIN_MATES) & (Xc[:, j] <= mmed - FOLD_LOG2)
            for i in np.where(low)[0]:
                cls[i, j] = "near_absent"
                reason[i, j] = f"detected, {2 ** (mmed[i] - Xc[i, j]):.0f}-fold below its {nd[i]} detecting mix-mates"
    out = pd.DataFrame({"gene": np.repeat(M.index.to_numpy(), D.shape[1]), "sample_id": np.tile(M.columns.to_numpy(), D.shape[0]),
                        "mnar_class": cls.ravel(), "mnar_reason": reason.ravel()})
    out["mnar_flag"] = out.mnar_class.isin(["absent_mates_detect", "near_absent"])
    return out
