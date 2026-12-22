"""The PROTRIDER input: batch correction (`--batch_correction`), then the choice of reference channels (`--references_per_fit`).

  mix_median_z      default: no input change; after the fit z minus the protein's median z in its batch
                    and p, padj and the calls recomputed (call_flags).
  bridge_rowshift   on log2 values, per batch and protein subtract (mean of the batch's bridge channels - grand mean of all bridge channels):
                    the limma-style row shift (mengchen18 RFunctionCollection rowshift). A protein missing in a batch's
                    bridges takes (mean of the batch - mean of the batch means) instead.
  pooled_reference  the same with the pooled-reference channels (is_pool) as the reference.
  none              no correction.

Reference channels (is_bridge, is_pool) are the same sample measured in every batch. Many copies of one sample in a fit are learned as normal, so only
`references_per_fit` of them (default 1, the best covered) go into PROTRIDER; the correction uses all of them first. Missing values stay missing.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

MODES = ("mix_median_z", "bridge_rowshift", "pooled_reference", "none")


def rowshift(M: pd.DataFrame, batch: pd.Series, ref: pd.Series) -> tuple[pd.DataFrame, pd.DataFrame]:
    """M: genes x samples (linear). batch, ref: per sample. Returns (corrected linear matrix, shifts genes x batches in log2)."""
    L = np.log2(M.where(M > 0))
    b = batch.reindex(L.columns); r = ref.reindex(L.columns).fillna(False).astype(bool)
    if not r.any():
        raise ValueError("no reference channel (is_bridge / is_pool) in the sample sheet")
    grand_ref = L.loc[:, r].mean(axis=1)
    batch_mean = L.T.groupby(b.to_numpy()).mean().T
    ref_mean = L.loc[:, r].T.groupby(b[r].to_numpy()).mean().T.reindex(columns=batch_mean.columns)
    # batches without a reference value go to the level of the batches that have one
    base = batch_mean.where(ref_mean.notna()).mean(axis=1).fillna(batch_mean.mean(axis=1))
    S = ref_mean.sub(grand_ref, axis=0).fillna(batch_mean.sub(base, axis=0))
    out = L - S.reindex(columns=b).fillna(0.0).set_axis(L.columns, axis=1)      # a sample without a batch is left as it is
    return 2.0 ** out, S


def correct(M: pd.DataFrame, sheet: pd.DataFrame, mode: str, batch_col: str = "mix") -> tuple[pd.DataFrame, dict]:
    assert mode in MODES, mode
    if mode in ("mix_median_z", "none"):
        return M, {"mode": mode, "input_changed": False}
    from .schema import label
    s = sheet.set_index("sample_id")
    col = "is_bridge" if mode == "bridge_rowshift" else "is_pool"
    if col not in s:
        raise ValueError(f"{mode} needs the sample-sheet column {col}")
    ref = s[col].astype(str).str.upper().isin(["TRUE", "1", "YES"])
    out, S = rowshift(M, label(sheet, batch_col, M.columns), ref)
    return out, {"mode": mode, "input_changed": True, "batches": int(S.shape[1]), "reference_channels": int(ref.reindex(M.columns).fillna(False).sum()),
                 "shift_abs_median_log2": round(float(np.nanmedian(np.abs(S.to_numpy()))), 4)}


def fit_input(M: pd.DataFrame, sheet: pd.DataFrame, mode: str, batch_col: str = "mix", references_per_fit: int = 1) -> tuple[pd.DataFrame, dict]:
    """correct(), then drop all but the best covered reference channels."""
    out, qc = correct(M, sheet, mode, batch_col)
    s = sheet.set_index("sample_id")
    is_ref = pd.Series(False, index=s.index)
    for c in ("is_bridge", "is_pool"):
        if c in s:
            is_ref |= s[c].astype(str).str.upper().isin(["TRUE", "1", "YES"])
    refs = [c for c in M.columns if is_ref.get(c, False)]
    keep = set(M[refs].notna().sum().sort_values(ascending=False, kind="stable").index[:references_per_fit])
    out = out[[c for c in out.columns if c not in refs or c in keep]]
    return out, {**qc, "reference_channels": len(refs), "reference_channels_in_fit": len(keep), "samples_in_fit": int(out.shape[1])}
