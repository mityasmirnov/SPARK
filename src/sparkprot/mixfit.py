"""MixFit: a mix-aware outlier caller without an autoencoder.

Per gene g, log2 intensity (sample-median centred) of sample i in TMT mix m:  L = mu_g + u_gm + e_gi.
Estimating the mix effect u from the mix's own samples makes their residuals sum to ~0 (pairwise z correlation -1/(n-1)).
MixFit estimates u from two independent sources and combines them by BLUP:
  members  median of the OTHER samples of the mix (leave-one-out; variance 1.57 sigma^2 / n)
  anchor   the bridge replicate(s) of the mix against the bridge median over mixes (variance tau^2 / k)
Variance components per gene from moments across mixes: s_u^2 = cov(members, anchor), sigma^2 = pooled robust within-mix variance,
tau^2 = var(anchor) - s_u^2. Mixes without a bridge use members only; with no bridge in the cohort, s_u^2 = var(mix medians) - 1.57 sigma^2 / n. z = residual / robust sd.
p-values: two-sided, from a Student t fitted (location 0) to all z of the run; BH within each sample.
A mix with fewer than 5 bridged mixes in the cohort uses its members only (the shared variance cannot be estimated from a few pairs). A sample alone in its
mix is corrected with the bridge, or gets no z when there is none. Outlier p-values are conservative: the pooled null has heavy tails.
Optional cross-fitted PCA (k > 0) removes shared low-rank structure; whole mixes form the folds, so a sample's own mix never fits its components.
"""
from __future__ import annotations

import warnings

import numpy as np
import pandas as pd
from scipy.stats import t as student_t

from .fdr import adjust

MED_VAR = 1.57  # variance of a median of normal values relative to the mean's
MAD_CLIP = 4.0
MIN_SAMPLES = 3      # a mix enters the variance estimates with at least this many scored samples
MIN_BRIDGED = 5      # bridged mixes needed to estimate the shared mix variance from member-bridge pairs
MODES = ("none", "members", "members_loo", "bridge", "blup", "blup_loo")


def prepare(M: pd.DataFrame, sheet: pd.DataFrame, min_detected: float = 0.7):
    """M: genes x samples, linear intensity (NaN / <= 0 = missing). Genes detected in fewer than min_detected of the scored samples are dropped first, so they
    touch neither the sample median nor the components. Returns log2 matrix (scored samples, then bridges), mix labels, bridge flags, column ids, genes."""
    s = sheet.set_index("sample_id")
    if "exclude" in s:
        s = s[~s.exclude.astype(bool)]
    if "mix" not in s or s["mix"].isna().all():
        raise ValueError("MixFit needs a 'mix' column in the sample sheet")
    s = s[s.index.isin(M.columns) & s["mix"].notna() & s["mix"].astype(str).ne("")]
    br = s.get("is_bridge", pd.Series(False, index=s.index)).astype(bool)
    cols = list(s.index[~br]) + list(s.index[br])
    X = M[cols].astype(float)
    X = X.where(X > 0)
    X = X[X.iloc[:, : int((~br).sum())].notna().mean(axis=1) >= min_detected]
    L = np.log2(X).to_numpy()
    L = L - np.nanmedian(L, axis=0, keepdims=True)
    return L, s.loc[cols, "mix"].astype(str).to_numpy(), br.loc[cols].to_numpy(), cols, X.index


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
    few = both.sum(axis=1) < MIN_BRIDGED
    su2 = np.where(few | np.isnan(su2), su2_m, su2)
    tau2 = np.where(few | np.isnan(vb), 1e6, np.maximum(vb - su2, 0.05 * vb + 1e-6))      # 1e6: the bridge gets no weight
    return sigma2, su2, tau2


def fit(L, mix, bridge, mode="blup_loo", alpha=1.0):
    """z of the scored samples (bridge False) and their residual log2 (L - mu - u_hat)."""
    assert mode in MODES, mode
    per = np.where(~bridge)[0]
    mu = np.nanmedian(L[:, per], axis=1)
    R = L[:, per] - mu[:, None]
    size = {m: int((mix[per] == m).sum()) for m in pd.unique(mix[per])}
    mixes = [m for m in size if size[m] >= MIN_SAMPLES] + [m for m in size if size[m] < MIN_SAMPLES]      # the variance estimates use the first ones
    groups = [np.where(mix[per] == m)[0] for m in mixes]
    big = sum(len(i) >= MIN_SAMPLES for i in groups)
    bidx = [np.where(bridge & (mix == m))[0] for m in mixes]
    bm = np.column_stack([np.nanmean(L[:, i], axis=1) if len(i) else np.full(L.shape[0], np.nan) for i in bidx]) if groups else np.empty((L.shape[0], 0))
    if bm.size and not np.isnan(bm).all():
        bm = bm - np.nanmedian(bm[:, :big] if big and not np.isnan(bm[:, :big]).all() else bm, axis=1, keepdims=True)
    kb = np.array([len(i) for i in bidx])
    U = np.zeros_like(R)
    if groups:
        use = slice(0, big) if big else slice(None)
        sigma2, su2, tau2 = components(R, bm[:, use], groups[use])
        for g, idx in enumerate(groups):
            if len(idx) == 1 and mode != "none":       # nobody to compare with: the bridge alone, or not testable
                U[:, idx[0]] = alpha * np.nan_to_num(su2 / np.maximum(su2 + tau2 / kb[g], 1e-9) * bm[:, g]) if kb[g] else np.nan
                continue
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
    """Residual of each sample from the top-k components learned on the other mixes' samples; rescaled per gene by robust sd. Missing cells stay missing.
    The components are learned from and projected on z capped at +-6, so that no single value steers them. Returns (z, capped z): the residual of the value as
    it is, for calls, and of the capped value, for complex scores, where one extreme member must not carry the complex."""
    X = np.nan_to_num(np.clip(Z, -6, 6)).T
    X = X - X.mean(axis=0)
    um = pd.unique(mix)
    folds = min(folds, len(um))
    if folds < 2 or k <= 0:
        return Z, Z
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
    capped = (out / np.maximum(s, 1e-6)).T
    excess = Z - np.clip(Z, -6, 6)                       # what the cap took away, on the same scale
    return np.where(np.isnan(Z), np.nan, capped + excess / np.maximum(s, 1e-6)[:, None]), np.where(np.isnan(Z), np.nan, capped)


def within_mix_correlation(Z, mix):
    """Mean pairwise correlation of z profiles inside mixes (>= 4 samples) and the zero-sum expectation -1/(n-1)."""
    C = np.corrcoef(np.nan_to_num(np.clip(Z, -6, 6)).T)
    rs, ex = [], []
    for m in pd.unique(mix):
        idx = np.where(mix == m)[0]
        if len(idx) >= 4:
            rs.append(C[np.ix_(idx, idx)][np.triu_indices(len(idx), 1)].mean()); ex.append(-1 / (len(idx) - 1))
    return (float(np.mean(rs)), float(np.mean(ex))) if rs else (float("nan"), float("nan"))


def call(M: pd.DataFrame, sheet: pd.DataFrame, mode="blup_loo", k=100, padj_cutoff=0.1, min_detected=0.7):
    """Long table in PROTRIDER summary columns (sampleID, proteinID, PROTEIN_LOG2FC, PROTEIN_ZSCORE, PROTEIN_PVALUE, PROTEIN_PADJ, PROTEIN_outlier) plus a QC dict.
    Genes detected in fewer than min_detected of the scored samples are skipped; BH within each sample; two-sided p from a Student t fitted to all z."""
    L, mix, bridge, cols, genes = prepare(M, sheet, min_detected)
    Z, E = fit(L, mix, bridge, mode)
    pm = mix[~bridge]
    Zf, Zc = crossfit_pca(Z, pm, k) if k else (Z, Z)
    samples = [c for c, b in zip(cols, bridge) if not b]
    # z tails are heavier than normal (the mix-effect estimate error is shared within a mix): p from a Student t fitted to the pooled z (loc 0)
    zz = Zf[~np.isnan(Zf)]
    zz = np.random.default_rng(0).choice(zz, min(len(zz), 200_000), replace=False)
    df, _, scale = student_t.fit(zz, floc=0)
    P = 2 * student_t.sf(np.abs(Zf) / scale, df)
    Q = np.column_stack([adjust(P[:, j]) for j in range(P.shape[1])]) if P.size else P
    t = pd.DataFrame({"sampleID": np.repeat(samples, len(genes)), "proteinID": np.tile(genes, len(samples)),
                      "PROTEIN_LOG2FC": E.T.ravel(), "PROTEIN_ZSCORE": Zf.T.ravel(), "PROTEIN_ZSCORE_CAPPED": Zc.T.ravel(), "PROTEIN_PVALUE": P.T.ravel(), "PROTEIN_PADJ": Q.T.ravel()})
    t = t[t.PROTEIN_ZSCORE.notna()].reset_index(drop=True)
    t["PROTEIN_outlier"] = t.PROTEIN_PADJ < padj_cutoff
    w0, ex = within_mix_correlation(fit(L, mix, bridge, "members")[0], pm)
    w1, _ = within_mix_correlation(Zf, pm)
    n = t.groupby("sampleID").PROTEIN_outlier.sum()
    qc = {"mode": mode, "pca_k": k, "genes": int(len(genes)), "samples": len(samples), "bridges": int(bridge.sum()), "mixes": int(len(pd.unique(pm))),
          "within_mix_r_members_mean": round(w0, 3), "within_mix_r_mixfit": round(w1, 3), "zero_sum_expectation": round(ex, 3), "null_t_df": round(float(df), 2), "null_t_scale": round(float(scale), 3), "outliers": int(t.PROTEIN_outlier.sum()),
          "calls_per_sample_median": float(n.median()) if len(n) else 0.0, "samples_not_testable": int(len(samples) - len(n))}
    return t, qc
