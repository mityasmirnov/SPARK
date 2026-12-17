"""QC of external (label-free / DIA) protein reports (port of cowrd Scripts/proteomics/external_qc.py and external_identity.py; same metrics).

One report = one batch; reports and tissues are never combined.
  summary   runs, samples, protein groups, groups detected per run (median), groups detected in all runs, missing share, imputed export
            (a report without any missing value is flagged: missing-value flags must not be used on it), technical-replicate CV
            (linear, median over the proteins quantified in all replicates, median over samples).
  identity  profile = log2 intensity minus the protein's median over runs (proteins quantified in >= 90 % of runs); Pearson r between runs
            (>= 500 shared proteins); replicate pairs vs different-sample pairs: medians, 95th percentile of different pairs, AUC, and the
            share of replicate runs whose best-matching run is a replicate of the same sample.
  runs      per run: groups detected, missing share.
A run sheet (run, sample) defines which runs are replicates of one sample; without it every run is its own sample.
"""
from __future__ import annotations

import itertools

import numpy as np
import pandas as pd

from .schema import Search


def run_table(X: pd.DataFrame) -> pd.DataFrame:
    return pd.DataFrame({"run": X.columns, "groups_detected": X.notna().sum().to_numpy(), "missing_share": X.isna().mean().round(4).to_numpy()})


def summary(s: Search, runs: pd.DataFrame | None = None) -> dict:
    X = s.X
    key = runs.set_index("run")["sample"].reindex(X.columns).fillna(pd.Series(X.columns, index=X.columns)) if runs is not None else pd.Series(X.columns, index=X.columns)
    cv = []
    for _, g in key.groupby(key):
        if len(g) >= 2:
            v = X[g.index]; v = v[v.notna().all(axis=1)]
            if len(v):
                cv.append(float((v.std(axis=1) / v.mean(axis=1)).median()))
    det = X.notna().sum()
    return {"runs": int(X.shape[1]), "samples": int(key.nunique()), "protein_groups": int(X.shape[0]), "detected_per_run_median": float(det.median()),
            "detected_in_all_runs": int(X.notna().all(axis=1).sum()), "missing_share": round(float(X.isna().mean().mean()), 4),
            "imputed_export": bool(X.notna().all().all()), "tech_replicate_cv_median": round(float(np.median(cv)), 3) if cv else None}


def identity(s: Search, runs: pd.DataFrame) -> dict:
    X = np.log2(s.X)
    X = X[X.notna().mean(axis=1) >= 0.9]
    Y = X.sub(X.median(axis=1), axis=0)
    C = Y.corr(min_periods=500)
    key = runs.set_index("run")["sample"].reindex(Y.columns).fillna(pd.Series(Y.columns, index=Y.columns))
    multi = key.map(key.value_counts()) > 1
    rep, oth = [], []
    for a, b in itertools.combinations(Y.columns, 2):
        (rep if key[a] == key[b] else oth).append(C.at[a, b])
    rep, oth = np.array(rep, float), np.array(oth, float)
    if not len(rep) or not len(oth):
        return {"replicate_pairs": int(len(rep)), "other_pairs": int(len(oth))}
    auc = (pd.Series(np.r_[rep, oth]).rank().to_numpy()[: len(rep)].sum() - len(rep) * (len(rep) + 1) / 2) / (len(rep) * len(oth))
    reps = [c for c in Y.columns if multi[c] and C[c].drop(c).notna().any()]
    top1 = [key[C[c].drop(c).idxmax()] == key[c] for c in reps]
    return {"proteins": int(Y.shape[0]), "replicate_pairs": int(len(rep)), "replicate_r_median": round(float(np.median(rep)), 3), "other_pairs": int(len(oth)),
            "other_r_median": round(float(np.median(oth)), 3), "other_r_p95": round(float(np.percentile(oth, 95)), 3), "auc": round(float(auc), 3),
            "replicate_runs": len(reps), "best_match_is_own_replicate": int(sum(top1)), "best_match_share": round(float(np.mean(top1)), 3)}
