"""Input batch correction before PROTRIDER (DESIGN section 2.1; `--batch_correction`).

  mix_median_z      default, the served convention: no input change; after the fit z minus the protein's median z in its batch
                    (PROTEIN_ZSCORE_MIXCENTRED, written by the call flags).
  bridge_rowshift   on log2 values, per batch and protein subtract (mean of the batch's bridge channels - grand mean of all bridge channels):
                    the limma-style row shift (mengchen18 RFunctionCollection rowshift; cowrd bridge_audit.py). A protein missing in a batch's
                    bridges takes (mean of the batch - mean of the batch means) instead.
  pooled_reference  the same with the pooled-reference channels (is_pool) as the reference.
  none              no correction.
Reference channels stay in the matrix (PROTRIDER fits them like any sample); missing values stay missing.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

MODES = ("mix_median_z", "bridge_rowshift", "pooled_reference", "none")


def rowshift(M: pd.DataFrame, batch: pd.Series, ref: pd.Series) -> tuple[pd.DataFrame, pd.DataFrame]:
    """M: genes x samples (linear). batch, ref: per sample. Returns (corrected linear matrix, shifts genes x batches in log2)."""
    L = np.log2(M.where(M > 0))
    b = batch.reindex(L.columns).astype(str); r = ref.reindex(L.columns).fillna(False).astype(bool)
    if not r.any():
        raise ValueError("no reference channel (is_bridge / is_pool) in the sample sheet")
    grand_ref = L.loc[:, r].mean(axis=1)
    batch_mean = L.T.groupby(b.to_numpy()).mean().T
    grand_batch = batch_mean.mean(axis=1)
    shifts = {}
    for k in b.unique():
        refs = L.columns[(b == k) & r]
        s = (L[refs].mean(axis=1) - grand_ref) if len(refs) else pd.Series(np.nan, index=L.index)
        shifts[k] = s.fillna(batch_mean[k] - grand_batch)
    S = pd.DataFrame(shifts)
    out = L - S[b.to_numpy()].set_axis(L.columns, axis=1)
    return 2.0 ** out, S


def correct(M: pd.DataFrame, sheet: pd.DataFrame, mode: str, batch_col: str = "mix") -> tuple[pd.DataFrame, dict]:
    assert mode in MODES, mode
    if mode in ("mix_median_z", "none"):
        return M, {"mode": mode, "input_changed": False}
    s = sheet.set_index("sample_id")
    col = "is_bridge" if mode == "bridge_rowshift" else "is_pool"
    if col not in s:
        raise ValueError(f"{mode} needs the sample-sheet column {col}")
    ref = s[col].astype(str).str.upper().isin(["TRUE", "1", "YES"])
    out, S = rowshift(M, s[batch_col], ref)
    return out, {"mode": mode, "input_changed": True, "batches": int(S.shape[1]), "reference_channels": int(ref.reindex(M.columns).fillna(False).sum()),
                 "shift_abs_median_log2": round(float(np.nanmedian(np.abs(S.to_numpy()))), 4)}
