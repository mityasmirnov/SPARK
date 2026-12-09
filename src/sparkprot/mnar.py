"""MNAR (missing not at random) class per (gene, sample), with a readable reason.

Adopted rule of 2026-10-28 (cowrd CHECKED_LEDGER; Scripts/proteomics/mnar_rules_v2.py "proposed: R1 or R4"; classes as Scripts/proteomics/mnar_v13.py):
  absent_mates_detect  not detected, >= 3 mix-mates, >= half of them detect it (R1)
  near_absent          detected, >= 8-fold (3 log2) below the gene's cohort median on per-sample median-centred log2 values,
                       gene detected in >= 20 samples; not assessed in a whole mix shifted > 3 log2 (QC mix_intensity_shift) (R4)
  batch_floor          not detected, >= 3 mates, fewer than half detect it (a detection floor of the mix, not sample-specific)
  few_mates            not detected, < 3 mates (not testable)
  never_seen           not detected in any sample
  detected             otherwise
Mates = the other samples of the sample's mix; an optional `family` column in the sheet leaves relatives out (as cowrd does).
"""
from __future__ import annotations

import numpy as np
import pandas as pd

MIN_MATES, SHARE, FOLD_LOG2, MIN_DET, MIX_SHIFT = 3, 0.5, 3.0, 20, 3.0


def classify(M: pd.DataFrame, samples: pd.DataFrame, min_detected: int = MIN_DET) -> pd.DataFrame:
    """M = genes x samples intensity (NaN = not detected). Long table: gene, sample_id, mnar_class, mnar_flag, mnar_reason."""
    s = samples.set_index("sample_id").reindex(M.columns)
    mix = s["mix"].astype(str).to_numpy()
    fam = s["family"].astype(str).to_numpy() if "family" in s else np.array([f"_{i}" for i in range(len(s))])
    D = M.notna().to_numpy()
    X = np.log2(M.to_numpy(float))
    Xc = X - np.nanmedian(X, axis=0)[None, :]
    med = np.nanmedian(Xc, axis=1)
    pm = np.nanmedian(X, axis=0)
    shifted = np.abs(pm - np.nanmedian(pm)) > MIX_SHIFT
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
        if not shifted[j]:
            low = D[:, j] & (n_all >= min_detected) & (Xc[:, j] <= med - FOLD_LOG2)
            for i in np.where(low)[0]:
                cls[i, j] = "near_absent"
                reason[i, j] = f"detected {2 ** (med[i] - Xc[i, j]):.0f}-fold below the cohort median"
    out = pd.DataFrame({"gene": np.repeat(M.index.to_numpy(), D.shape[1]), "sample_id": np.tile(M.columns.to_numpy(), D.shape[0]),
                        "mnar_class": cls.ravel(), "mnar_reason": reason.ravel()})
    out["mnar_flag"] = out.mnar_class.isin(["absent_mates_detect", "near_absent"])
    return out
