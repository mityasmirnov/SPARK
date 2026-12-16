"""MixFit: a mix-aware outlier caller without an autoencoder (port of cowrd pipelines/outliers/mixfit.py; same model, same defaults).

Per gene g, log2 intensity (sample-median centred) of sample i in TMT mix m:  L = mu_g + u_gm + e_gi.
Estimating the mix effect u from the mix's own samples makes their residuals sum to ~0 (pairwise z correlation -1/(n-1)).
MixFit estimates u from two independent sources and combines them by BLUP:
  members  median of the OTHER samples of the mix (leave-one-out; variance 1.57 sigma^2 / n)
  anchor   the bridge replicate(s) of the mix against the bridge median over mixes (variance tau^2 / k)
Variance components per gene from moments across mixes: s_u^2 = cov(members, anchor), sigma^2 = pooled robust within-mix variance,
tau^2 = var(anchor) - s_u^2. Mixes without a bridge use members only; with no bridge in the cohort, s_u^2 = var(mix medians) - 1.57 sigma^2 / n. z = residual / robust sd.
p-values: two-sided, from a Student t fitted (location 0) to all z of the run; BH within each sample.
Optional cross-fitted PCA (k > 0) removes shared low-rank structure; whole mixes form the folds, so a sample's own mix never fits its components.
"""
from __future__ import annotations

import warnings

import numpy as np
import pandas as pd
from scipy.stats import t as student_t

MED_VAR = 1.57  # variance of a median of normal values relative to the mean's
MAD_CLIP = 4.0
MIN_SAMPLES = 3
MODES = ("none", "members", "members_loo", "bridge", "blup", "blup_loo")


def prepare(M: pd.DataFrame, sheet: pd.DataFrame):
    """M: genes x samples, linear intensity (NaN / <= 0 = missing). Returns log2 matrix (scored samples, then bridges), mix labels, bridge flags, column ids."""
    s = sheet.set_index("sample_id")
    if "exclude" in s:
        s = s[~s.exclude.astype(bool)]
    if "mix" not in s or s["mix"].isna().all():
        raise ValueError("MixFit needs a 'mix' column in the sample sheet")
    s = s[s.index.isin(M.columns) & s["mix"].notna() & s["mix"].astype(str).ne("")]
    br = s.get("is_bridge", pd.Series(False, index=s.index)).astype(bool)
    cols = list(s.index[~br]) + list(s.index[br])
    X = M[cols].astype(float)
    L = np.log2(X.where(X > 0)).to_numpy()
    L = L - np.nanmedian(L, axis=0, keepdims=True)
    return L, s.loc[cols, "mix"].astype(str).to_numpy(), br.loc[cols].to_numpy(), cols


def _clip_mad(x, k=MAD_CLIP):
    med = np.nanmedian(x, axis=1, keepdims=True)
    sd = 1.4826 * np.nanmedian(np.abs(x - med), axis=1, keepdims=True)
    return np.clip(x, med - k * sd, med + k * sd)


def components(R, Bm, groups):
    """Per gene: within-mix variance sigma^2, shared mix variance s_u^2, bridge noise tau^2 (moments across mixes)."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)  # all-NaN rows (no bridge) are expected
        return _components(R, Bm, groups)


def _components(R, Bm, groups):
    num = np.zeros(R.shape[0]); den = np.zeros(R.shape[0])
    for idx in groups:
        x = R[:, idx]
        k = np.sum(~np.isnan(x), axis=1)
        v = 1.4826**2 * np.nanmedian(np.abs(x - np.nanmedian(x, axis=1, keepdims=True)), axis=1) ** 2
        ok = k >= 2
        num += np.where(ok, v * (k - 1), 0); den += np.where(ok, k - 1, 0)
    sigma2 = num / np.maximum(den, 1)
    m = _clip_mad(np.column_stack([np.nanmedian(R[:, idx], axis=1) for idx in groups]))
    Bc = _clip_mad(Bm)
    both = ~np.isnan(m) & ~np.isnan(Bc)
    mc = np.where(both, m - np.nanmean(np.where(both, m, np.nan), axis=1, keepdims=True), np.nan)
    bc = np.where(both, Bc - np.nanmean(np.where(both, Bc, np.nan), axis=1, keepdims=True), np.nan)
    with np.errstate(all="ignore"):
        su2 = np.maximum(np.nanmean(mc * bc, axis=1), 0)
        vb = np.nanvar(bc, axis=1)
        # no bridge pairs for the gene (cohort without bridges): s_u^2 from the members alone, var(mix medians) - 1.57 sigma^2 / n
        n = np.array([len(i) for i in groups])
        su2_m = np.maximum(np.nanvar(m, axis=1) - MED_VAR * sigma2 * np.mean(1 / n), 0)
    su2 = np.where(np.isnan(su2), su2_m, su2)
    tau2 = np.where(np.isnan(vb), 1.0, np.maximum(vb - su2, 0.05 * vb + 1e-6))
    return sigma2, su2, tau2


def fit(L, mix, bridge, mode="blup_loo", alpha=1.0):
    """z of the scored samples (bridge False) and their residual log2 (L - mu - u_hat)."""
    assert mode in MODES, mode
    per = np.where(~bridge)[0]
    mu = np.nanmedian(L[:, per], axis=1)
    R = L[:, per] - mu[:, None]
    mixes = [m for m in pd.unique(mix[per]) if (mix[per] == m).sum() >= MIN_SAMPLES]
    groups = [np.where(mix[per] == m)[0] for m in mixes]
    bidx = [np.where(bridge & (mix == m))[0] for m in mixes]
    bm = np.column_stack([np.nanmean(L[:, i], axis=1) if len(i) else np.full(L.shape[0], np.nan) for i in bidx]) if groups else np.empty((L.shape[0], 0))
    if bm.size and not np.isnan(bm).all():
        bm = bm - np.nanmedian(bm, axis=1, keepdims=True)
    kb = np.array([len(i) for i in bidx])
    U = np.zeros_like(R)
    if groups:
        sigma2, su2, tau2 = components(R, bm, groups)
        for g, idx in enumerate(groups):
            b = bm[:, g]
            full = np.nanmedian(R[:, idx], axis=1)
            for j in idx:
                others = idx[idx != j]
                m, n = (np.nanmedian(R[:, others], axis=1), max(len(others), 1)) if mode in ("members_loo", "blup_loo") else (full, len(idx))
                m = np.nan_to_num(m)
                if mode == "none":
                    u = np.zeros(R.shape[0])
                elif mode in ("members", "members_loo"):
                    u = m
                elif mode == "bridge":
                    u = np.nan_to_num(b)
                else:
                    c = su2; a = c + MED_VAR * sigma2 / n
                    if kb[g] > 0:
                        d = c + tau2 / kb[g]
                        det = np.maximum(a * d - c * c, 1e-9)
                        u = c * ((tau2 / kb[g]) * m + (MED_VAR * sigma2 / n) * np.nan_to_num(b)) / det
                        u = np.where(np.isnan(b), c / np.maximum(a, 1e-9) * m, u)
                    else:
                        u = c / np.maximum(a, 1e-9) * m
                U[:, j] = alpha * u
    E = R - U
    s = 1.4826 * np.nanmedian(np.abs(E - np.nanmedian(E, axis=1, keepdims=True)), axis=1)
    return E / np.maximum(s, 1e-6)[:, None], E


def crossfit_pca(Z, mix, k=100, folds=10, seed=0):
    """Residual of each sample from the top-k components learned on the other mixes' samples; rescaled per gene by robust sd. Missing cells stay missing."""
    X = np.nan_to_num(np.clip(Z, -6, 6)).T
    X = X - X.mean(axis=0)
    um = pd.unique(mix)
    folds = min(folds, len(um))
    if folds < 2 or k <= 0:
        return Z
    rng = np.random.default_rng(seed)
    fold = {m: i % folds for i, m in enumerate(rng.permutation(um))}
    f = np.array([fold[m] for m in mix])
    out = np.zeros_like(X)
    for g in range(folds):
        tr, te = f != g, f == g
        _, _, Vt = np.linalg.svd(X[tr], full_matrices=False)
        V = Vt[:min(k, len(Vt) - 1)].T
        out[te] = X[te] - (X[te] @ V) @ V.T
    s = 1.4826 * np.median(np.abs(out - np.median(out, axis=0)), axis=0)
    res = (out / np.maximum(s, 1e-6)).T
    return np.where(np.isnan(Z), np.nan, res)


def within_mix_correlation(Z, mix):
    """Mean pairwise correlation of z profiles inside mixes (>= 4 samples) and the zero-sum expectation -1/(n-1)."""
    C = np.corrcoef(np.nan_to_num(np.clip(Z, -6, 6)).T)
    rs, ex = [], []
    for m in pd.unique(mix):
        idx = np.where(mix == m)[0]
        if len(idx) >= 4:
            rs.append(C[np.ix_(idx, idx)][np.triu_indices(len(idx), 1)].mean()); ex.append(-1 / (len(idx) - 1))
    return (float(np.mean(rs)), float(np.mean(ex))) if rs else (float("nan"), float("nan"))


def _bh(p):
    out = np.full_like(p, np.nan); ok = ~np.isnan(p); q = p[ok]; n = len(q)
    if n:
        o = np.argsort(q); r = q[o] * n / np.arange(1, n + 1)
        r = np.minimum.accumulate(r[::-1])[::-1]; tmp = np.empty(n); tmp[o] = np.minimum(r, 1); out[ok] = tmp
    return out


def call(M: pd.DataFrame, sheet: pd.DataFrame, mode="blup_loo", k=100, padj_cutoff=0.1, min_detected=0.3):
    """Long table in PROTRIDER summary columns (sampleID, proteinID, PROTEIN_LOG2FC, PROTEIN_ZSCORE, PROTEIN_PVALUE, PROTEIN_PADJ, PROTEIN_outlier) plus a QC dict.
    Genes detected in fewer than min_detected of the scored samples are skipped; BH within each sample; two-sided p from a Student t fitted to all z."""
    L, mix, bridge, cols = prepare(M, sheet)
    keep = np.mean(~np.isnan(L[:, ~bridge]), axis=1) >= min_detected
    L = L[keep]; genes = M.index[keep]
    Z, E = fit(L, mix, bridge, mode)
    pm = mix[~bridge]
    Zf = crossfit_pca(Z, pm, k) if k else Z
    samples = [c for c, b in zip(cols, bridge) if not b]
    # z tails are heavier than normal (the mix-effect estimate error is shared within a mix): p from a Student t fitted to the pooled z (loc 0)
    zz = Zf[~np.isnan(Zf)]
    zz = np.random.default_rng(0).choice(zz, min(len(zz), 200_000), replace=False)
    df, _, scale = student_t.fit(zz, floc=0)
    P = 2 * student_t.sf(np.abs(Zf) / scale, df)
    Q = np.column_stack([_bh(P[:, j]) for j in range(P.shape[1])]) if P.size else P
    t = pd.DataFrame({"sampleID": np.repeat(samples, len(genes)), "proteinID": np.tile(genes, len(samples)),
                      "PROTEIN_LOG2FC": E.T.ravel(), "PROTEIN_ZSCORE": Zf.T.ravel(), "PROTEIN_PVALUE": P.T.ravel(), "PROTEIN_PADJ": Q.T.ravel()})
    t = t[t.PROTEIN_ZSCORE.notna()].reset_index(drop=True)
    t["PROTEIN_outlier"] = t.PROTEIN_PADJ < padj_cutoff
    w0, ex = within_mix_correlation(fit(L, mix, bridge, "members")[0], pm)
    w1, _ = within_mix_correlation(Zf, pm)
    qc = {"mode": mode, "pca_k": k, "genes": int(len(genes)), "samples": len(samples), "bridges": int(bridge.sum()), "mixes": int(len(pd.unique(pm))),
          "within_mix_r_members_mean": round(w0, 3), "within_mix_r_mixfit": round(w1, 3), "zero_sum_expectation": round(ex, 3), "null_t_df": round(float(df), 2), "null_t_scale": round(float(scale), 3), "outliers": int(t.PROTEIN_outlier.sum())}
    return t, qc
