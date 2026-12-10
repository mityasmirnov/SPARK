"""Detectability per cell: the probability that a 50 % / 75 % loss of this protein would be called genome-wide in this sample's fit (detect_p50 / detect_p75).

Served-fit formula (cowrd Scripts/proteomics/detectability.py power_served; BY-only calibration by ClinVal, 2026-12-10):
    P = Phi((|log2FC| * s_gene * scale_fit - z_line_fit) / c_fit),   detect_p50: log2FC = -1, detect_p75: log2FC = -2
Coefficients are an INPUT (cohort-calibrated; not shipped): a directory with gene_sensitivity.parquet (ensembl_gene_id, N_ref, s, s_lo, s_hi, s_source),
fit_scale.parquet (fit_id, N_ref, scale, scale_lo, scale_hi, z_line, c, z_gw_at_Nfit) and manifest.json (fallback: cohort median of s at N_ref).
Interval: (s_lo, scale_lo) .. (s_hi, scale_hi). Known miscalibration (manifest): the formula over-predicts calls for small losses.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm


def load(coef_dir) -> dict:
    d = Path(coef_dir)
    return {"genes": pd.read_parquet(d / "gene_sensitivity.parquet"), "fits": pd.read_parquet(d / "fit_scale.parquet").set_index("fit_id"),
            "manifest": json.loads((d / "manifest.json").read_text())}


def detect(genes, fit_id: str, coef: dict, log2fc: float) -> pd.DataFrame:
    """One row per gene: p, p_lo, p_hi, s_source for a loss of |log2fc| in fit `fit_id` (genome-wide line)."""
    f = coef["fits"].loc[fit_id]
    G = coef["genes"]; G = G[G.N_ref == f.N_ref].drop_duplicates("ensembl_gene_id").set_index("ensembl_gene_id")
    med = float(coef["manifest"]["fallback"]["median_s_by_N_ref"][str(int(f.N_ref))])
    g = pd.Index(pd.Series(genes, dtype=str).str.split(".").str[0])
    s, lo, hi = (G[c].reindex(g).to_numpy(float) for c in ("s", "s_lo", "s_hi"))
    src = G.s_source.reindex(g).fillna("cohort_median").to_numpy()
    s = np.where(np.isnan(s), med, s); lo = np.where(np.isnan(lo), s, lo); hi = np.where(np.isnan(hi), s, hi)
    a = abs(log2fc)
    p = lambda ss, sc: norm.cdf((a * ss * sc - f.z_line) / f.c)  # noqa: E731
    return pd.DataFrame({"p": p(s, f.scale), "p_lo": p(lo, f.scale_lo), "p_hi": p(hi, f.scale_hi), "s_source": src}, index=g)


def _selftest():
    coef = {"genes": pd.DataFrame({"ensembl_gene_id": ["G1"], "N_ref": [150], "s": [2.0], "s_lo": [1.5], "s_hi": [2.5], "s_source": ["measured_paired"]}),
            "fits": pd.DataFrame({"fit_id": ["f"], "N_ref": [150], "scale": [2.0], "scale_lo": [1.9], "scale_hi": [2.1], "z_line": [4.0], "c": [1.0]}).set_index("fit_id"),
            "manifest": {"fallback": {"median_s_by_N_ref": {"150": 1.0}}}}
    r = detect(["G1", "G2"], "f", coef, -1)
    assert abs(r.loc["G1", "p"] - 0.5) < 1e-9 and r.loc["G2", "s_source"] == "cohort_median" and r.loc["G1", "p_lo"] < r.loc["G1", "p"] < r.loc["G1", "p_hi"]
    assert (detect(["G1"], "f", coef, -2).p > r.p.iloc[0]).all()


if __name__ == "__main__":
    _selftest(); print("ok")
