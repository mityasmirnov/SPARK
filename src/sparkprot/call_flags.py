"""PROTRIDER calls after batch centring, with mix-mate and stability flags. Every later step reads this table.

Centring (`--batch_correction mix_median_z`, the default): z and log2 fold change minus the gene's median within the sample's batch (TMT mix), then p,
adjusted p per sample and the call are recomputed from the centred z, with the threshold, correction and side of the PROTRIDER config. p uses the null the fit used: Gaussian, or for a Student-t fit each
gene's own degrees of freedom (z is then scaled by the t scale, so a Gaussian p would over-call). A gene measured in fewer than MIN_BATCH samples of
the batch, or a sample without a batch, is left as it is: the median of a few channels is noise. The values of the fit are kept in *_UNCENTRED columns.

Flags, all on the z that is called:
  n_mixmates_also_outlier  for |z| > 2: other samples of the batch with |z| > 2 in the same gene and direction
  mixmate_shared           at least 2 such samples. Shown, never removed.
  call_stable              for calls, when the fit has z intervals (PROTEIN_ZSCORE_q025 / _q975): false when the interval reaches |z| < 2. Without
                           intervals: missing = not assessed. PROTRIDER's own STABLE_CALL (called in >= 80 % of the subsample fits) is kept as it is.
PROTRIDER's own rank columns and *_CENTRED fold-change columns refer to the uncentred fit.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats

from .fdr import adjust_within
from .schema import label

# Below 5 channels the median of the batch is noisier than the batch shift it removes, and centring makes the calls worse.
MIN_BATCH = 5
CENTRED = ["PROTEIN_ZSCORE", "PROTEIN_LOG2FC", "PROTEIN_FC", "PROTEIN_PVALUE", "PROTEIN_PADJ", "PROTEIN_outlier"]


def _true(s: pd.Series) -> pd.Series:
    return s.astype(str).str.upper().eq("TRUE")


def batch_of(t: pd.DataFrame, sheet: pd.DataFrame, column: str) -> pd.Series:
    """Batch label per row; missing where the sheet has none."""
    return t["sampleID"].astype(str).map(label(sheet, column, sheet["sample_id"]))


def centre_on_batch(t: pd.DataFrame, batch: pd.Series, padj_cutoff: float = 0.1, dof: pd.Series | None = None, method: str = "by",
                    sided: str = "two-sided") -> tuple[pd.DataFrame, int]:
    """Centre z / log2FC on the batch median and recompute p, padj and the call. Returns the table and the number of samples in which nothing was centred."""
    is_t = t["pvalDistribution"].astype(str).eq("t").any() if "pvalDistribution" in t else False
    if is_t and dof is None:
        raise ValueError("the fit used a Student-t null: centring needs its degrees of freedom (--fit-parameters fit_parameters.csv)")
    t = t.assign(**{f"{c}_UNCENTRED": t[c] for c in CENTRED if c in t})
    z = pd.to_numeric(t["PROTEIN_ZSCORE"], errors="coerce")
    use = z.groupby([batch, t["proteinID"]]).transform("count").ge(MIN_BATCH) & batch.notna()
    shift = lambda v: v.groupby([batch, t["proteinID"]]).transform("median").where(use, 0.0)  # noqa: E731
    dz = shift(z); zc = z - dz
    t["PROTEIN_ZSCORE"] = zc
    for c in ("PROTEIN_ZSCORE_q025", "PROTEIN_ZSCORE_q975"):  # the interval moves with its z
        if c in t:
            t[c] = pd.to_numeric(t[c], errors="coerce") - dz
    if "PROTEIN_LOG2FC" in t:
        fc = pd.to_numeric(t["PROTEIN_LOG2FC"], errors="coerce"); t["PROTEIN_LOG2FC"] = fc - shift(fc)
        if "PROTEIN_FC" in t:
            t["PROTEIN_FC"] = 2.0 ** t["PROTEIN_LOG2FC"]
    x = {"two-sided": zc.abs(), "left": -zc, "right": zc}[sided]
    p = (2 if sided == "two-sided" else 1) * (stats.t.sf(x, t["proteinID"].map(dof)) if is_t else stats.norm.sf(x))
    t["PROTEIN_PVALUE"] = p
    t["PROTEIN_PADJ"] = adjust_within(p, t["sampleID"].astype(str), method)
    t["PROTEIN_outlier"] = t["PROTEIN_PADJ"] < padj_cutoff
    return t, int(t["sampleID"].nunique() - t.loc[use, "sampleID"].nunique())


def flag(summary: pd.DataFrame, sheet: pd.DataFrame, centre: bool = True, batch_column: str = "mix", padj_cutoff: float = 0.1,
         dof: pd.Series | None = None, **stat) -> tuple[pd.DataFrame, dict]:
    t, batch = summary.copy(), batch_of(summary, sheet, batch_column)
    qc = {"z": "not centred (no batch labels)" if centre else "not centred"}
    if centre and batch.notna().any():
        qc["calls_uncentred"] = int(_true(t["PROTEIN_outlier"]).sum())
        t, left = centre_on_batch(t, batch, padj_cutoff, dof, **stat)
        qc.update(z="centred on the batch median", samples_not_centred=left)
    z = pd.to_numeric(t["PROTEIN_ZSCORE"], errors="coerce")
    big = z.abs().gt(2) & batch.notna()
    n = t[big].groupby([batch[big], t.loc[big, "proteinID"], z[big] < 0])["sampleID"].transform("nunique") - 1
    t["n_mixmates_also_outlier"] = n.reindex(t.index).astype("Int64")
    t["mixmate_shared"] = t["n_mixmates_also_outlier"].ge(2)
    call = _true(t["PROTEIN_outlier"]) if "PROTEIN_outlier" in t else pd.Series(False, index=t.index)
    shared = int((call & t["mixmate_shared"].fillna(False)).sum())
    qc.update(calls=int(call.sum()), calls_mixmate_shared=shared, shared_share=round(shared / max(int(call.sum()), 1), 4))
    if {"PROTEIN_ZSCORE_q025", "PROTEIN_ZSCORE_q975"} <= set(t.columns):
        lo, hi = t["PROTEIN_ZSCORE_q025"].astype(float), t["PROTEIN_ZSCORE_q975"].astype(float)
        t["call_stable"] = pd.Series(np.where(z > 0, lo >= 2, hi <= -2), index=t.index).astype("boolean").where(call & lo.notna() & hi.notna())
        qc.update(calls_assessed=int(t["call_stable"].notna().sum()), calls_stable=int(t["call_stable"].fillna(False).sum()))
    if "STABLE_CALL" in t:
        qc["calls_stable_call_rate_0.8"] = int((call & _true(t["STABLE_CALL"])).sum())
    return t, qc

