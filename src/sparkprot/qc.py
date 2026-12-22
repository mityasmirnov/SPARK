"""Per-sample proteome QC with fail / warn flags.

Metrics per sample: proteins quantified; missing share among genes quantified in >= 50 % of samples; median log2 intensity and its shift from its
TMT mix's median; whole-mix shift against the cohort; Spearman correlation with the median profile of the other samples of its mix, with the
cohort median profile and with the mix's reference (bridge) channel(s); MaxQuant identification rate of the mix (optional, summary.txt);
outlier calls (padj < 0.1) and strong outliers (|z| > 4) from a caller summary (optional); sex from the reporter level of chrY proteins
relative to the male channels of the mix; identity call (optional table).
Checks: fail = proteins (< median - 5 MAD), mix correlation (< median - 5 MAD), sex (expression sex differs from recorded), identity
(mismatch candidate); warn = missing share (> median + 5 MAD), median shift (|shift| > 1 log2), whole-mix shift (> 3 log2), reference
correlation (< median - 5 MAD), mix identification rate (< median - 5 MAD of mixes), outlier burden (calls > max(30, median + 5 MAD)),
sex ambiguous, identity ambiguous. QC labels samples; it never removes them.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from .schema import label

YGENES = {"ENSG00000129824": "RPS4Y1", "ENSG00000067048": "DDX3Y", "ENSG00000198692": "EIF1AY", "ENSG00000012817": "KDM5D",
          "ENSG00000183878": "UTY", "ENSG00000114374": "USP9Y", "ENSG00000067646": "ZFY", "ENSG00000165246": "NLGN4Y"}
FAIL = ["proteins", "corr_mix", "sex", "identity"]


def mad_lo(v, k=5):
    v = v.dropna(); return v.median() - k * 1.4826 * (v - v.median()).abs().median()


def mad_hi(v, k=5):
    v = v.dropna(); return v.median() + k * 1.4826 * (v - v.median()).abs().median()


def flag(t: pd.DataFrame):
    """Checks and verdict on a per-sample metrics table; returns (t with flag_* / qc_status / qc_reasons, F, fail, warn). Thresholds are taken over the rows of t."""
    F = pd.DataFrame(index=t.index)
    F["proteins"] = (t.proteins_quantified < mad_lo(t.proteins_quantified)).astype(float)
    F["corr_mix"] = np.where(t.corr_mix.isna(), np.nan, (t.corr_mix < mad_lo(t.corr_mix)).astype(float))
    rec = t.sex_recorded.where(t.sex_recorded.isin(["male", "female"]))
    F["sex"] = np.where(rec.isna() | t.sex_expr.isna() | (t.sex_expr == "ambiguous"), np.nan, (t.sex_expr != rec).astype(float))
    F["identity"] = np.where(t.identity_call.isna() | t.identity_call.isin(["not_scored", "reference_like"]), np.nan,
                             (t.identity_call == "mismatch_candidate").astype(float))
    F["missing_share"] = (t.missing_share_core > mad_hi(t.missing_share_core)).astype(float)
    F["median_shift"] = (t.median_shift_mix.abs() > 1).astype(float)
    mixall = t.groupby("experiment").median_log2.median()
    t["mix_shift_cohort"] = t.experiment.map(mixall - mixall.median())
    F["mix_intensity_shift"] = (t.mix_shift_cohort.abs() > 3).astype(float)
    F["corr_reference"] = np.where(t.corr_reference.isna(), np.nan, (t.corr_reference < mad_lo(t.corr_reference)).astype(float))
    mixrate = t.drop_duplicates("experiment").set_index("experiment").msms_id_rate
    F["mix_id_rate"] = np.where(t.msms_id_rate.isna(), np.nan, (t.msms_id_rate < mad_lo(mixrate)).astype(float))
    F["outlier_burden"] = np.where(t.outlier_calls.isna(), np.nan, (t.outlier_calls > max(30, mad_hi(t.outlier_calls))).astype(float))
    F["sex_ambiguous"] = np.where(rec.isna(), np.nan, (t.sex_expr == "ambiguous").astype(float))
    F["identity_ambiguous"] = np.where(t.identity_call.isna() | t.identity_call.isin(["not_scored", "reference_like"]), np.nan,
                                       (t.identity_call == "ambiguous").astype(float))
    t = t.join(F.add_prefix("flag_"))
    fail = (F[FAIL] == 1).any(axis=1)
    warn = ~fail & (F.drop(columns=FAIL) == 1).any(axis=1)
    t["qc_status"] = np.select([fail, warn], ["fail", "warn"], "pass")
    t["qc_reasons"] = F.apply(lambda r: ";".join(k for k, v in r.items() if v == 1), axis=1)
    return t, F, fail, warn


def metrics(X: pd.DataFrame, sheet: pd.DataFrame, summary: pd.DataFrame | None = None, msms: pd.DataFrame | None = None,
            identity: pd.DataFrame | None = None) -> pd.DataFrame:
    """X: genes (unversioned ENSG) x samples, linear intensity (NaN / 0 = not quantified). sheet: sample_id, mix, plex, is_bridge, sex (optional).
    msms: experiment (= mix), msms_id_rate. identity: sample_id, identity_call."""
    X = X.copy(); X.index = X.index.astype(str).str.replace(r"\..*$", "", regex=True)
    s = sheet.set_index("sample_id")
    X = X[[c for c in X.columns if c in s.index]]
    mix = label(sheet, "mix", X.columns).fillna("no mix")                  # samples without a mix are compared with each other
    Q = X.fillna(0) > 0
    L = np.log2(X.where(Q))
    t = pd.DataFrame(index=X.columns); t.index.name = "sample_id"
    t["experiment"] = mix
    t["plex"] = s["plex"].reindex(t.index) if "plex" in s else np.nan
    t["sex_recorded"] = s["sex"].reindex(t.index).astype(str).str.lower() if "sex" in s else np.nan
    t["reference_channel"] = s["is_bridge"].reindex(t.index).fillna(False).astype(bool) if "is_bridge" in s else False
    t["proteins_quantified"] = Q.sum()
    core = Q.mean(1) >= 0.5
    t["missing_share_core"] = 1 - Q[core].mean()
    t["median_log2"] = L.median()
    t["median_shift_mix"] = t.median_log2 - t.groupby("experiment").median_log2.transform("median")
    Lc = L[core]; R = Lc.rank()
    t["corr_cohort"] = R.corrwith(Lc.median(1).rank(), method="pearson")
    cm, cr = {}, {}
    for _, ids in t.groupby("experiment").groups.items():
        ids = list(ids); refs = [i for i in ids if t.at[i, "reference_channel"]]
        for i in ids:
            others = [j for j in ids if j != i]
            if others:
                cm[i] = R[i].corr(Lc[others].median(1).rank())
            rr = [j for j in refs if j != i]
            if rr:
                cr[i] = R[i].corr(Lc[rr].median(1).rank())
    t["corr_mix"] = pd.Series(cm, dtype=float); t["corr_reference"] = pd.Series(cr, dtype=float)
    # MaxQuant names its experiments as the sheet's run_label (older sheets: as the mix)
    rate = msms.set_index("experiment").msms_id_rate if msms is not None else pd.Series(dtype=float)
    t["msms_id_rate"] = label(sheet, "run_label", t.index).map(rate).astype(float).fillna(t.experiment.map(rate))
    if summary is not None:
        u = summary.rename(columns={"sampleID": "sample", "SAMPLE_ID": "sample"})
        padj = pd.to_numeric(u.get("PROTEIN_PADJ"), errors="coerce"); z = pd.to_numeric(u.get("PROTEIN_ZSCORE"), errors="coerce")
        t["outlier_calls"] = (padj < 0.1).groupby(u["sample"]).sum().reindex(t.index)
        t["strong_outliers"] = (z.abs() > 4).groupby(u["sample"]).sum().reindex(t.index)
    else:
        t["outlier_calls"] = np.nan; t["strong_outliers"] = np.nan
    # sex: per chrY protein the sample's log2 (minus its median) relative to the highest channel of its mix (a male), median over the chrY proteins;
    # when the mix's highest level is > 2 log2 below the cohort's typical mix maximum (no male in the mix), relative to that cohort level.
    y = [g for g in YGENES if g in L.index] or [g for g in YGENES.values() if g in L.index]  # Ensembl keys (TMT) or symbols (label-free)
    if y:
        Ly = L.loc[y].sub(t.median_log2, axis=1)
        mx = Ly.T.groupby(t.experiment).max().T
        # the male level: from the mixes with a recorded male when sexes are recorded (without one it is unknown), else from all mixes
        male = t.experiment[t.sex_recorded == "male"].unique() if t.sex_recorded.isin(["male", "female"]).any() else mx.columns
        ref = mx[list(male)].median(1)
        rel = [Ly[list(ids)].sub(mx[e].where(mx[e] >= ref - 2, ref), axis=0) for e, ids in t.groupby("experiment").groups.items()]
        t["chrY_score"] = pd.concat(rel, axis=1).median().reindex(t.index)
        t["sex_expr"] = np.select([t.chrY_score >= -1.5, t.chrY_score <= -2.5], ["male", "female"], "ambiguous")
        # label-free: a female has no chrY value at all, where most males of the batch have at least two proteins
        seen = Ly.notna(); usual = pd.DataFrame({e: seen.loc[:, (t.experiment == e) & (t.sex_expr == "male")].mean(axis=1) >= 0.5 for e in t.experiment.unique()})
        none = ~seen.any() & t.experiment.map(usual.sum() >= 2)
        t.loc[t.chrY_score.isna(), "sex_expr"] = np.nan
        t.loc[none, "sex_expr"] = np.where(t.sex_recorded[none] == "male", "ambiguous", "female")   # no value may also be low depth: never a fail
    else:
        t["chrY_score"] = np.nan; t["sex_expr"] = np.nan
    t["identity_call"] = identity.set_index("sample_id").identity_call.reindex(t.index) if identity is not None else np.nan
    return t


def msms_rate(summary_txt) -> pd.DataFrame:
    """MaxQuant summary.txt -> experiment, msms_id_rate (MS/MS identified over MS/MS, summed over the experiment's raw files)."""
    sm = pd.read_csv(summary_txt, sep="\t", low_memory=False)
    sm = sm[sm["Raw file"].ne("Total") & sm.Experiment.notna() & sm["Raw file"].ne(sm.Experiment)]
    rows = []
    for e, g in sm.groupby("Experiment"):
        a, b = pd.to_numeric(g["MS/MS Identified"], errors="coerce").sum(), pd.to_numeric(g["MS/MS"], errors="coerce").sum()
        rows.append({"experiment": str(e), "msms_id_rate": a / b if b else np.nan})
    return pd.DataFrame(rows)


def run(X, sheet, summary=None, msms=None, identity=None) -> tuple[pd.DataFrame, dict]:
    t, F, fail, warn = flag(metrics(X, sheet, summary, msms, identity))
    agg = {"samples": int(len(t)), "fail": int(fail.sum()), "warn_only": int(warn.sum()),
           "flags": {c: {"level": "fail" if c in FAIL else "warn", "assessed": int(F[c].notna().sum()), "flagged": int((F[c] == 1).sum())} for c in F},
           "sex_recorded_vs_expression": pd.crosstab(t.sex_recorded.fillna("NA"), t.sex_expr.fillna("NA")).to_dict() if t.sex_expr.notna().any() else {}}
    return t.reset_index(), agg
