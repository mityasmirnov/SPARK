"""MNAR = an aberrant MISSING VALUE (owner definition 2026-12-09), plus a secondary low-intensity flag; one row per (gene, sample) with a readable reason.

Rules as decided by analysis (cowrd register A-2026-12-09-28, docs/projects/spark/MNAR_FOLD_RULE_2026-12-09.md; cut-offs chosen by nested person-grouped CV,
the same choice in 100 of 100 outer folds; served from cowrd release v15.88). Values are log2, median-centred per sample. Mix-mates = the other samples of the
same TMT mix, the sample's own family left out (optional `family` column in the sheet); cohort = all samples outside the family.
  missing_value  (primary flag)    no value in this sample although every mix-mate (at least 3) and at least 90 % of the cohort quantify the protein
  near_absent    (secondary flag)  quantified, but at least 4 times below the median of the same protein in the mix-mates that quantify it (at least 3)
  missing        not flagged: no value, but the mix-mates / cohort do not meet the rule (reason says how many quantify it)
  few_mates      no value, fewer than 3 mix-mates quantify the protein (not assessable)
  never_seen     no value in any sample
  detected       otherwise
On 297 solved causal pairs (served cowrd matrix): missing_value 1.0 % of causal pairs at 0 false flags per control proteome; near_absent 22.2 % at 18;
the old rule (>= 8x below the COHORT median) 14.5 % at 180 (it flags proteins that are low in a whole mix, the mix-mate artefact).
"""
from __future__ import annotations

import numpy as np
import pandas as pd

MIN_MATES, MATE_SHARE, COHORT_SHARE, FOLD = 3, 1.0, 0.9, 4.0


def classify(M: pd.DataFrame, samples: pd.DataFrame, mate_share: float = MATE_SHARE, cohort_share: float = COHORT_SHARE, fold: float = FOLD) -> pd.DataFrame:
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
        out_fam = fam != fam[j]
        n_out = max(int(out_fam.sum()), 1)
        coh = D[:, out_fam].sum(axis=1) / n_out  # cohort share outside the family
        for i in np.where(miss)[0]:
            if n_all[i] == 0:
                cls[i, j] = "never_seen"
            elif nd[i] < MIN_MATES:
                cls[i, j], reason[i, j] = "few_mates", f"no value; only {nd[i]} of {nm} mix-mates quantify it (needs {MIN_MATES})"
            elif nd[i] >= mate_share * nm - 1e-9 and coh[i] >= cohort_share - 1e-9:
                cls[i, j] = "missing_value"
                reason[i, j] = f"missing only in this sample; quantified in {nd[i]}/{nm} mix-mates and {coh[i]:.0%} of the cohort"
            else:
                cls[i, j], reason[i, j] = "missing", f"no value; quantified in {nd[i]}/{nm} mix-mates and {coh[i]:.0%} of the cohort (below the rule)"
        if nm >= MIN_MATES:
            with np.errstate(all="ignore"):
                mmed = np.nanmedian(np.where(D[:, mates], Xc[:, mates], np.nan), axis=1)
            low = D[:, j] & (nd >= MIN_MATES) & (Xc[:, j] <= mmed - np.log2(fold))
            for i in np.where(low)[0]:
                cls[i, j] = "near_absent"
                reason[i, j] = f"quantified, {2 ** (mmed[i] - Xc[i, j]):.0f} times below the median of its {nd[i]} quantifying mix-mates"
    out = pd.DataFrame({"gene": np.repeat(M.index.to_numpy(), D.shape[1]), "sample_id": np.tile(M.columns.to_numpy(), D.shape[0]),
                        "mnar_class": cls.ravel(), "mnar_reason": reason.ravel()})
    out["mnar_flag"] = out.mnar_class == "missing_value"
    out["near_absent_flag"] = out.mnar_class == "near_absent"
    return out
