"""Optional imputation of the protein matrix before PROTRIDER (port of cowrd Scripts/proteomics/impute_protein_fill.py; same methods, seeds, settings).

OFF by default. In our cohort every method was negative or neutral for finding causal proteins (cowrd reports IMPUTE_PROTEIN_2026-11-05_v2,
MNAR_REPORT_2026-10-28): top-1 recovery -6.4 to -2.0 points, calls per proteome 17 -> 24-47; the owner chose missing-value flags instead
(2026-10-29). Offered for cohorts and comparisons where an imputed input is wanted. Imputation is in log2 intensity, written back as intensities.
  mindet      every missing value of a sample = the 1 % quantile of its observed log2 intensities (imputeLCMD MinDet)
  qrilc       per sample a normal fitted to the upper 70 % of the observed values by quantile regression; missing values drawn from it,
              truncated above the sample's lowest observed value (samples with < 50 observed values are left as they are)
  knn         k = 10 nearest samples (nan-euclidean distance, distance weighted)
  svd         iterative low-rank SVD (rank 30, 40 iterations; hard-rank softImpute)
  missforest  random forest (30 trees) per gene with missing values on the 40 leading principal components, two sweeps
Genes detected in fewer than `floor` of the samples are dropped first.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

METHODS = ("none", "mindet", "qrilc", "knn", "svd", "missforest")


def mindet(L):
    out = L.copy(); q = np.nanquantile(L, 0.01, axis=0); r, c = np.where(np.isnan(L)); out[r, c] = q[c]
    return out


def qrilc(L, seed=7):
    from scipy.stats import norm, truncnorm
    rng = np.random.default_rng(seed); out = L.copy()
    for j in range(L.shape[1]):
        x = L[:, j]; obs = np.sort(x[~np.isnan(x)]); miss = np.isnan(x)
        if miss.sum() == 0 or len(obs) < 50:
            continue
        p = (np.arange(1, len(obs) + 1) - 0.5) / len(obs); sel = p >= 0.3
        slope, icpt = np.polyfit(norm.ppf(p[sel]), obs[sel], 1)
        mu, sd = icpt, max(slope, 1e-3)
        out[miss, j] = truncnorm.rvs(-np.inf, (obs[0] - mu) / sd, loc=mu, scale=sd, size=int(miss.sum()), random_state=int(rng.integers(1 << 30)))
    return out


def knn(L, k=10):
    from sklearn.impute import KNNImputer
    return KNNImputer(n_neighbors=k, weights="distance").fit_transform(L.T).T


def svd(L, rank=30, iters=40):
    from sklearn.utils.extmath import randomized_svd
    M = np.isnan(L); X = np.where(M, np.nanmean(L, axis=1, keepdims=True), L)
    rank = min(rank, min(L.shape) - 1)
    for _ in range(iters):
        mu = X.mean(axis=1, keepdims=True)
        U, S, Vt = randomized_svd(X - mu, rank, n_iter=3, random_state=0)
        X = np.where(M, (U * S) @ Vt + mu, L)
    return X


def missforest(L, n_pc=40, sweeps=2, jobs=4, seed=11):
    from joblib import Parallel, delayed
    from sklearn.ensemble import RandomForestRegressor
    from sklearn.utils.extmath import randomized_svd
    M = np.isnan(L); X = np.where(M, np.nanmean(L, axis=1, keepdims=True), L)
    with_na = np.where(M.any(axis=1))[0]; n_pc = min(n_pc, min(L.shape) - 1)

    def one(g, P):
        obs = ~M[g]
        if obs.sum() < 30:
            return g, None
        rf = RandomForestRegressor(n_estimators=30, max_features="sqrt", min_samples_leaf=3, n_jobs=1, random_state=seed + g)
        rf.fit(P[obs], L[g, obs]); return g, rf.predict(P[~obs])

    for _ in range(sweeps):
        mu = X.mean(axis=1, keepdims=True)
        _, S, Vt = randomized_svd(X - mu, n_pc, n_iter=3, random_state=0)
        P = (Vt * S[:, None]).T
        for g, pred in Parallel(n_jobs=jobs)(delayed(one)(g, P) for g in with_na):
            if pred is not None:
                X[g, M[g]] = pred
    return X


FILL = {"mindet": mindet, "qrilc": qrilc, "knn": knn, "svd": svd, "missforest": missforest}


def impute(M: pd.DataFrame, method: str, floor: float = 0.3, threads: int = 4) -> tuple[pd.DataFrame, pd.DataFrame]:
    """M: genes x samples intensities (NaN / <= 0 = missing). Returns (imputed intensities of the eligible genes, mask True = imputed cell)."""
    assert method in METHODS, method
    X = M.where(M > 0)
    X = X[X.notna().mean(axis=1) >= floor]
    if method == "none":
        return X, X.isna()
    L = np.log2(X.to_numpy(np.float64))
    F = FILL[method](L.copy(), jobs=threads) if method == "missforest" else FILL[method](L.copy())
    return pd.DataFrame(2.0 ** F, index=X.index, columns=X.columns), pd.DataFrame(np.isnan(L), index=X.index, columns=X.columns)
