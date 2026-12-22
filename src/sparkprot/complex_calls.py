"""Calibrated complex calls and mitotype scores on outlier z.

Scores:
  complex   mean member z per complex (>= 2 quantified members and >= half of the annotated), standardised per complex across samples;
            complex_z = standardised mean (negative = loss).
  mitotype  mean member z per pathway (>= 3 quantified genes, coverage >= 0.3); score_abs and score_rel (centred within the sample)
            as robust z against the cohort, sign flipped so that a high score is a loss; ranked within the sample.
Calibration of the complex score (default null: leave one sample out):
  adjust    complex_z_adj = complex_z minus the complex's median within its plex (plexes with >= 6 samples), minus the sample's median over
            complexes, divided by the sample's MAD (rescaled to the pooled MAD).
  null      leave-one-sample-out robust centre / scale per complex (every sample is in the null; option 'twopass': trimmed reference, 30 % cap).
  p         scaled-t fitted to the left and right tail separately, per stratum of quantified members (2-3, 4-6, 7-12, 13+; < 2,000 values per
            tail falls back to the pooled fit); two-sided p = min(1, 2 x directional).
  call      BH within the sample; call = padj < 0.1 and |complex_z| >= 2; withheld (0) for samples listed as QC-failed.
  rule      `call` = the default complex rule: complex_z <= -3, >= 3 observed members, >= 1 member and >= 30 % of members
            with z <= -2, not carried by one member; withheld for QC-failed samples. complex_call keeps the padj call above.
  driven    complex_single_member_driven (all cells): without its most extreme member the mean z falls below half of the complex mean.
"""
from __future__ import annotations

import re

import numpy as np
import pandas as pd
from scipy import stats

from .complexes.scaled_t_null import fit_scaled_t_null
from .fdr import adjust_within

STRATA = ((2, 3), (4, 6), (7, 12), (13, 10**9))
MIN_NULL = 2000
THRESHOLD = 0.1
MIN_Z = 2.0
MIN_BATCH = 6
MIN_RULE = 12
MT_BARE = re.compile(r"^(ND[1-6]L?|CO[1-3]|ATP[68]|CYB)$")


# ---------- inputs
def z_matrix(summary: pd.DataFrame) -> pd.DataFrame:
    """PROTRIDER / MixFit summary (sampleID, proteinID, PROTEIN_ZSCORE) -> genes x samples; several rows of a gene are averaged."""
    s = summary.rename(columns={"sampleID": "sample", "proteinID": "gene", "SAMPLE_ID": "sample", "geneID": "gene"})
    col = "PROTEIN_ZSCORE_CAPPED" if "PROTEIN_ZSCORE_CAPPED" in s else "PROTEIN_ZSCORE"      # MixFit: one extreme member must not carry a complex
    s = s.assign(z=pd.to_numeric(s[col], errors="coerce"), gene=s.gene.astype(str).str.upper())
    return s.pivot_table(index="gene", columns="sample", values="z", aggfunc="mean")


def load_sets(table: pd.DataFrame, unit: str, gene: str) -> tuple[dict, dict]:
    """Members per unit (upper-case gene keys) and the annotated size. CORUM's split mtDNA names (an 'MT' row plus ND1, CO2, ...) are rejoined to MT-<name>."""
    sets: dict[str, set] = {}
    for u, g in zip(table[unit].astype(str), table[gene].astype(str).str.strip().str.upper()):
        sets.setdefault(u, set()).add(g)
    for k, s in sets.items():
        if "MT" in s:
            sets[k] = {f"MT-{g}" if MT_BARE.match(g) else g for g in s if g != "MT"}
    return sets, {k: len(s) for k, s in sets.items()}


# ---------- scores
def _robust(L):
    med = np.nanmedian(L, 1, keepdims=True)
    mad = 1.4826 * np.nanmedian(np.abs(L - med), 1, keepdims=True)
    pos = mad[np.isfinite(mad) & (mad > 0)]
    fl = np.quantile(pos, 0.05) if pos.size else np.nan
    return med, np.fmax(mad, fl)


def unit_scores(kind: str, sets: dict, nsub: dict, G: pd.DataFrame) -> pd.DataFrame:
    """Long table: sample, unit, n_quantified, n_annotated, mean_z and the scores (complex: complex_z; mitotype: score_abs, score_rel, ranks)."""
    genes = list(G.index); gix = {g: i for i, g in enumerate(genes)}
    names = [n for n, m in sets.items() if sum(g in gix for g in m) >= 2]
    M = np.zeros((len(names), len(genes)))
    for i, n in enumerate(names):
        for g in sets[n]:
            if g in gix:
                M[i, gix[g]] = 1.0
    V = G.to_numpy(float)
    S, C = M @ np.nan_to_num(V), M @ np.isfinite(V).astype(float)
    n_ann = np.array([nsub[n] for n in names], float)[:, None]
    ok = ((C >= 2) & (C >= n_ann / 2.0)) if kind == "complex" else ((C >= 3) & (C >= 0.3 * n_ann))
    L = np.where(ok, S / np.maximum(C, 1), np.nan)
    i, j = np.nonzero(ok)
    t = pd.DataFrame({"sample": np.asarray(G.columns)[j], "unit": np.array(names, dtype=object)[i], "n_quantified": C[i, j].astype(int),
                      "n_annotated": n_ann[i, 0].astype(int), "mean_z": L[i, j]})
    with np.errstate(all="ignore"):
        if kind == "complex":
            mu, sd = np.nanmean(L, 1, keepdims=True), np.nanstd(L, 1, ddof=1, keepdims=True)
            sd = np.where(sd > 1e-9, sd, np.nan)
            t["complex_z"] = ((L - mu) / sd)[i, j]
        else:
            ma, sa = _robust(L)
            R = L - np.nanmean(L, 0, keepdims=True)
            mr, sr = _robust(R)
            t["score_abs"], t["score_rel"] = (-(L - ma) / sa)[i, j], (-(R - mr) / sr)[i, j]
            for m in ("rel", "abs"):
                t[f"rank_{m}"] = t.groupby("sample")[f"score_{m}"].rank(ascending=False, method="min")
    return t


# ---------- calibration
def adjust(df: pd.DataFrame, plex: pd.Series | None) -> np.ndarray:
    d = df.assign(b=df["sample"].map(plex) if plex is not None else "all")
    nb = d.drop_duplicates("sample").groupby("b").size()
    ok = d.b.map(nb).fillna(0) >= MIN_BATCH
    z = d.complex_z - d.groupby(["b", "unit"]).complex_z.transform("median").where(ok, 0.0)
    z = z - z.groupby(d["sample"]).transform("median")
    sc = z.abs().groupby(d["sample"]).transform("median") * 1.4826
    return (z / np.clip(sc, 1e-6, None) * (z.abs().median() * 1.4826)).to_numpy(float)


def _floor(s):
    pos = s[np.isfinite(s) & (s > 0)]
    f = np.quantile(pos, 0.05) if pos.size else 1.0
    return np.where(np.isfinite(s), np.maximum(s, f), f)


def _rob(v):
    c = np.nanmedian(v, axis=1, keepdims=True)
    return c, 1.4826 * np.nanmedian(np.abs(v - c), axis=1, keepdims=True)


def _loo_median(M):
    """Median of each row without column j (NaN ignored), for every j: one sort per row instead of one median per left-out column."""
    order = np.argsort(M, axis=1)                                   # NaN last
    x = np.take_along_axis(M, order, axis=1)
    rank = np.empty_like(order); np.put_along_axis(rank, order, np.broadcast_to(np.arange(M.shape[1]), M.shape), axis=1)
    here = np.isfinite(M)
    m = np.isfinite(M).sum(1, keepdims=True) - here                 # values left; a missing cell takes nothing away
    rank = np.where(here, rank, M.shape[1])

    def at(k):                                                      # k-th smallest of the values left
        k = np.maximum(k, 0)
        return np.take_along_axis(x, np.minimum(k + (k >= rank), M.shape[1] - 1), axis=1)
    return np.where(m > 0, (at((m - 1) // 2) + at(m // 2)) / 2, np.nan)


def _rob_loo(M):
    """_rob without column j, for every j. A row has at most four different leave-one-out medians (the three around its middle, and the full median for
    its missing cells), so four passes of _loo_median over the absolute deviations give every MAD."""
    c = _loo_median(M); s = np.full_like(M, np.nan); todo = np.isfinite(c)
    while todo.any():
        ref = np.where(todo, c, np.inf).min(1, keepdims=True)
        now = todo & (c == ref)
        with np.errstate(invalid="ignore"):
            s = np.where(now, 1.4826 * _loo_median(np.abs(M - ref)), s)
        todo &= ~now
    return c, s


def cohort_scores(M: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """M: complexes x samples of complex_z_adj -> (twopass, leave-one-sample-out) scores."""
    c1, s1 = _rob(M)
    Z1 = (M - c1) / _floor(s1)
    flag = np.abs(Z1) > 3
    n_ok = np.isfinite(M).sum(1)
    for i in np.where(flag.sum(1) > np.floor(0.3 * n_ok))[0]:
        a = np.where(np.isfinite(Z1[i]), np.abs(Z1[i]), -np.inf)
        f = np.zeros(M.shape[1], bool); f[np.argsort(-a)[: int(0.3 * n_ok[i])]] = True; flag[i] = f
    c2, s2 = _rob(np.where(flag, np.nan, M))
    TP = (M - c2) / _floor(s2)
    LO = np.full_like(M, np.nan)
    c, s = _rob_loo(M)
    for j in range(M.shape[1]):
        LO[:, j] = (M[:, j] - c[:, j]) / _floor(s[:, j])
    return TP, LO


def _stratum(n):
    out = np.full(len(n), -1)
    for i, (lo, hi) in enumerate(STRATA):
        out[(n >= lo) & (n <= hi)] = i
    return out


def _fits(z, st, min_null=MIN_NULL):
    fits = {}
    for tail in ("left", "right"):
        pooled = fit_scaled_t_null(z[np.isfinite(z)], tail=tail, min_null=20)  # ponytail: pooled fit needs only 20 values so small cohorts still get a null
        fits[(tail, "pooled")] = pooled
        for i in range(len(STRATA)):
            f = fit_scaled_t_null(z[(st == i) & np.isfinite(z)], tail=tail, min_null=min_null)
            fits[(tail, i)] = f if f is not None else pooled
    return fits


def _p(z, st, fits):
    p = np.full(len(z), np.nan)
    for tail, m0 in (("left", z < 0), ("right", z > 0)):
        for i in range(len(STRATA)):
            sel = m0 & (st == i); f = fits[(tail, i)]
            if sel.any() and f is not None:
                p[sel] = np.minimum(1.0, 2 * stats.t.sf(np.abs(z[sel]) / f.scale, df=f.df))
    p[z == 0] = 1.0
    return p


def call_complexes(summary: pd.DataFrame, membership: pd.DataFrame, plex: pd.Series | None = None, failed: set | None = None,
                   null: str = "loso", min_null: int = MIN_NULL) -> tuple[pd.DataFrame, dict]:
    """Complex scores + calibrated calls. membership: geneID, COMPLEX (same gene key as the summary). plex: sample -> plex / TMT batch for the adjustment."""
    G = z_matrix(summary)
    sets, nsub = load_sets(membership, "COMPLEX", "geneID")
    if "N_subunits" in membership:                      # the annotated size, when some subunits could not be listed (no id)
        ann = pd.to_numeric(membership.N_subunits, errors="coerce").groupby(membership.COMPLEX.astype(str)).max()
        nsub = {k: int(max(n, ann.get(k) if pd.notna(ann.get(k)) else 0)) for k, n in nsub.items()}
    t = unit_scores("complex", sets, nsub, G).dropna(subset=["complex_z"]).reset_index(drop=True)
    t["complex_z_adj"] = adjust(t, plex)
    W = t.pivot(index="unit", columns="sample", values="complex_z_adj")
    TP, LO = cohort_scores(W.to_numpy(float))
    ri, cj = t.unit.map({k: i for i, k in enumerate(W.index)}).to_numpy(), t["sample"].map({k: j for j, k in enumerate(W.columns)}).to_numpy()
    t["complex_z_null"] = (LO if null == "loso" else TP)[ri, cj]
    st = _stratum(t.n_quantified.to_numpy(int))
    z = t.complex_z_null.to_numpy(float)
    fits = _fits(z, st, min_null)
    t["complex_p"] = _p(z, st, fits)
    t["complex_padj"] = adjust_within(t.complex_p.to_numpy(), t["sample"].to_numpy())
    t["complex_call_withheld"] = t["sample"].isin(failed or set()).astype("int16")
    t["complex_call"] = ((t.complex_padj < THRESHOLD) & (t.complex_z.abs() >= MIN_Z) & (t.complex_call_withheld == 0)).astype("int16")
    # optimised rule features from the observed members
    gix = {g: i for i, g in enumerate(G.index)}; cix = {c: j for j, c in enumerate(G.columns)}
    V = G.to_numpy(float); at = t["sample"].map(cix).to_numpy()
    n_down = np.zeros(len(t)); others = np.full(len(t), np.nan); mean = t.mean_z.to_numpy(float)
    for unit, rows in t.groupby("unit").indices.items():
        idx = [gix[g] for g in sets[unit] if g in gix]
        X = V[np.ix_(idx, at[rows])]
        obs = ~np.isnan(X); n = obs.sum(0)
        n_down[rows] = (np.where(obs, X, np.inf) <= -2).sum(0)
        tot = np.where(obs, X, 0).sum(0)
        top = np.where(mean[rows] < 0, np.where(obs, X, np.inf).min(0), np.where(obs, X, -np.inf).max(0))      # the member furthest in the complex's direction
        others[rows] = np.where(n > 1, (tot - top) / np.maximum(n - 1, 1), np.nan)
    single = (t.n_quantified.to_numpy() > 1) & (np.sign(mean) * others < 0.5 * np.abs(mean))
    t["complex_n_down"] = n_down.astype(int)
    t["complex_single_member_driven"] = single.astype(float)
    rule = ((t.complex_z <= -3) & (t.mean_z < 0) & (t.n_quantified >= 3) & (t.complex_n_down >= 1) & (t.complex_n_down / t.n_quantified >= 0.3) & ~single
            & (t.complex_call_withheld == 0))
    t["complex_call_rule"] = rule.astype("int16")
    t["call"] = t.complex_call_rule
    t = t.rename(columns={"unit": "complex"})
    qc = {"samples": int(t["sample"].nunique()), "complexes": int(t.complex.nunique()), "cells": int(len(t)), "null": null,
          "cells_p_lt_0.05": round(float(np.nanmean(t.complex_p < 0.05)), 4), "calls": int(t.call.sum()), "calls_padj_rule": int(t.complex_call.sum()),
          "calls_per_sample_median": float(t.groupby("sample").call.sum().median()),
          "fits": {f"{a}/{b}": (None if f is None else {"df": f.df, "scale": round(f.scale, 4), "n": f.n_null}) for (a, b), f in fits.items()}}
    n = int(t.groupby("complex")["sample"].nunique().median())
    if n < MIN_RULE:        # z is standardised with the sample itself: |z| <= (n - 1) / sqrt(n)
        qc["warning"] = f"{n} samples per complex: z cannot get far beyond {(n - 1) / n ** 0.5:.1f}, so the default rule (z <= -3) misses real losses; use complex_call"
    return t, qc


def mitotypes(summary: pd.DataFrame, gene_to_pathway: pd.DataFrame) -> pd.DataFrame:
    """Pathway mitotype scores per sample (gene_to_pathway: Gene, Pathway)."""
    sets, nsub = load_sets(gene_to_pathway, "Pathway", "Gene")
    return unit_scores("mitotype", sets, nsub, z_matrix(summary)).rename(columns={"unit": "pathway"})
