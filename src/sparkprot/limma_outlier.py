"""limma one-sample-against-the-rest outliers, as in the proteomics paper (port of cowrd Scripts/proteomics/rule_callers.py limma; same model).

The paper's R function (wrapper_aberrant_protein_expr_simple) in closed form: rows with at most 30 % missing; log2 after DESeq2-style size factors
(median of ratios over complete rows); per sample i the design is intercept + indicator of i (+ the TMT mix as a factor, the default). With the
indicator, i's coefficient is its value minus the mean of the other samples of its mix (or of all others), with unscaled variance 1 + 1/m; the
residual variance comes from the other samples only. Variances are moderated across rows per sample as limma's eBayes (fitFDist, squeezeVar);
two-sided moderated t; Benjamini-Yekutieli over rows per sample; z = coefficient / row sd. A sample alone in its mix is not testable with the covariate.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import special, stats


def trigamma_inverse(x):
    y = 0.5 + 1 / x
    for _ in range(50):
        tri = special.polygamma(1, y)
        dif = tri * (1 - tri / x) / special.polygamma(2, y)
        y = y + dif
        if np.max(-dif / y) < 1e-8:
            break
    return y


def fit_f_dist(s2, df):
    """limma::fitFDist without covariate: prior df d0 and prior variance s0^2."""
    ok = np.isfinite(s2) & (s2 > 0) & (df > 0)
    s2, df = s2[ok], df[ok]
    z = np.log(s2) - special.digamma(df / 2) + np.log(df / 2)
    emean = z.mean()
    evar = np.sum((z - emean) ** 2) / (len(z) - 1) - np.mean(special.polygamma(1, df / 2))
    if evar <= 0:
        return np.inf, np.exp(emean)
    d0 = 2 * trigamma_inverse(evar)
    return d0, np.exp(emean + special.digamma(d0 / 2) - np.log(d0 / 2))


def by_adjust(p):
    out = np.full_like(p, np.nan); ok = np.isfinite(p); n = ok.sum()
    if n:
        o = np.argsort(p[ok])
        q = p[ok][o] * n * np.sum(1 / np.arange(1, n + 1)) / np.arange(1, n + 1)
        q = np.minimum.accumulate(q[::-1])[::-1].clip(max=1)
        r = np.empty(n); r[o] = q; out[ok] = r
    return out


def limma_one_vs_rest(L, batch):
    """L: log2 rows x samples (NaN = missing); batch: integer label per sample (all zeros = no covariate). Returns coef, p, BY padj, z."""
    G, N = L.shape
    obs = ~np.isnan(L); Y = np.where(obs, L, 0.0)
    row_sd = np.nanstd(L, axis=1, ddof=1)
    Hb = np.eye(batch.max() + 1)[batch]
    nb, Sb, Qb = obs @ Hb, Y @ Hb, (Y ** 2) @ Hb
    with np.errstate(invalid="ignore", divide="ignore"):
        Wb = np.where(nb > 0, Qb - Sb ** 2 / np.where(nb > 0, nb, 1), 0.0)
    Wtot, ntot, Btot = Wb.sum(axis=1), obs.sum(axis=1), (nb > 0).sum(axis=1)
    coef, s2, df, v = (np.full((G, N), np.nan) for _ in range(4))
    for i in range(N):
        b, y, o = batch[i], Y[:, i], obs[:, i]
        m = nb[:, b] - o; S = Sb[:, b] - y * o; Q = Qb[:, b] - y ** 2 * o
        with np.errstate(invalid="ignore", divide="ignore"):
            W = np.where(m > 0, Q - S ** 2 / np.where(m > 0, m, 1), 0.0)
            ok = o & (m > 0)
            coef[:, i] = np.where(ok, y - S / np.where(m > 0, m, 1), np.nan)
            d = (ntot - o) - (Btot - ((nb[:, b] > 0) & (m == 0)))
            s2[:, i] = np.where(ok & (d > 0), (Wtot - Wb[:, b] + W) / np.where(d > 0, d, 1), np.nan)
            df[:, i] = np.where(ok & (d > 0), d, np.nan)
            v[:, i] = 1 + 1 / np.where(m > 0, m, np.nan)
    P = np.full((G, N), np.nan)
    for i in range(N):
        d0, s0 = fit_f_dist(s2[:, i], df[:, i])
        post = s2[:, i] if not np.isfinite(d0) else (d0 * s0 + df[:, i] * s2[:, i]) / (d0 + df[:, i])
        post = np.where(np.isfinite(d0), post, s0)
        tdf = df[:, i] + (d0 if np.isfinite(d0) else 1e6)
        with np.errstate(invalid="ignore", divide="ignore"):
            P[:, i] = 2 * stats.t.sf(np.abs(coef[:, i] / np.sqrt(post * v[:, i])), tdf)
    A = np.column_stack([by_adjust(P[:, i]) for i in range(N)])
    return coef, P, A, coef / row_sd[:, None]


def prepare(M: pd.DataFrame, max_missing: float = 0.3) -> np.ndarray:
    X = M.where(M > 0)
    X = X[X.isna().mean(axis=1) <= max_missing]
    L = np.log2(X.to_numpy(dtype=float))
    comp = ~np.isnan(L).any(axis=1)
    L = L - np.median(L[comp] - L[comp].mean(axis=1, keepdims=True), axis=0, keepdims=True)  # size factors on the log scale
    return X.index, L


def call(M: pd.DataFrame, sheet: pd.DataFrame, covariate: str | None = "mix", max_missing: float = 0.3, padj_cutoff: float = 0.1):
    """Long table in PROTRIDER summary columns + QC dict. Bridge replicates (is_bridge) and excluded samples are not fitted."""
    s = sheet.set_index("sample_id")
    keep = ~s.get("is_bridge", pd.Series(False, index=s.index)).astype(bool) & ~s.get("exclude", pd.Series(False, index=s.index)).astype(bool)
    cols = [c for c in M.columns if c in s.index and keep.get(c, False)]
    genes, L = prepare(M[cols].astype(float), max_missing)
    batch = pd.factorize(s.loc[cols, covariate].astype(str))[0] if covariate else np.zeros(len(cols), dtype=int)
    coef, P, A, Z = limma_one_vs_rest(L, batch)
    t = pd.DataFrame({"sampleID": np.repeat(cols, len(genes)), "proteinID": np.tile(np.asarray(genes), len(cols)),
                      "PROTEIN_LOG2FC": coef.T.ravel(), "PROTEIN_ZSCORE": Z.T.ravel(), "PROTEIN_PVALUE": P.T.ravel(), "PROTEIN_PADJ": A.T.ravel()})
    t = t[t.PROTEIN_PVALUE.notna()].reset_index(drop=True)
    t["PROTEIN_outlier"] = t.PROTEIN_PADJ < padj_cutoff
    qc = {"samples": len(cols), "genes_tested": int(len(genes)), "covariate": covariate or "none",
          "calls": int(t.PROTEIN_outlier.sum()), "calls_per_sample": round(float(t.PROTEIN_outlier.sum()) / max(len(cols), 1), 2)}
    return t, qc
