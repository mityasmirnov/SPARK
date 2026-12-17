"""Absolute quantification beside intensity (cowrd docs/projects/protrider2/OUTPUT_SPEC.md section 3.3, approved 2026-12-09; the main unit stays intensity).

  molar_ppm(search, rule)      molar share per sample: ppm_ij = 1e6 (R_ij / P_i) / sum_k (R_kj / P_k), R = reporter intensity, P = iBAQ peptides
                               (Schwanhaeusser 2011; ported from cowrd Scripts/proteomics/protein_ibaq_ppm.py and the builder's "__absolute"; the old "ng" label was wrong)
  histone_signal(search, sym)  H_j = summed reporter intensity of the protein groups whose lead gene is a core histone (H2A / H2B / H3 / H4 families),
                               at protein-group level because histone peptides are shared across paralogs
  copies_per_cell(...)         proteomic ruler (Wisniewski et al. 2014, MCP): copies_ij = (S_ij / H_j) * m_DNA * N_A / MW_i,
                               S = the protein's (mass-proportional) intensity, MW in g/mol, m_DNA = 6.5 pg DNA per diploid cell
                               (histone mass ~ DNA mass). Needs no protein amount per channel.
  normalised(value, norm_log, log, base)  value x base^(PROTRIDER normalised log - observed log); PROTRIDER's *_LOG2INT columns hold
                               the log of its log_func (natural log by default, log_func_name: log), so base = e unless the run used log2
Caveats: TMT MS3 reporter ratios are compressed (low-abundance values pulled towards the mix mean); the ruler assumes a diploid genome and
histone mass = DNA mass.
"""
from __future__ import annotations

import re

import numpy as np
import pandas as pd

from .rules import DEFAULT_RULE, assignment, clean_groups, gene_matrix, parse_members
from .schema import Search

M_DNA_G = 6.5e-12   # g DNA per diploid human cell
N_A = 6.02214076e23
CORE_HISTONE = re.compile(r"^(H2A|H2B|H3|H4|H2AZ|H2AX|H2AJ|MACROH2A)|^HIST[1-4]H(2A|2B|3|4)")


def molar_ppm(search: Search, rule: str = DEFAULT_RULE) -> pd.DataFrame:
    ib = search.groups.ibaq_peptides.where(search.groups.ibaq_peptides > 0)
    A = gene_matrix(search, rule, values=search.X.div(ib, axis=0))
    return A / A.sum() * 1e6


def histone_groups(search: Search, symbol_of) -> pd.Index:
    """Clean protein groups whose lead (first Ensembl) member is a core histone; symbol_of maps an unversioned ENSG to its symbol."""
    g = clean_groups(search.groups)
    out = []
    for gid, ids in zip(g.group_id, g.protein_ids):
        m = parse_members(ids)
        if m and CORE_HISTONE.search(str(symbol_of(m[0][2].split("_")[0]) or "")):
            out.append(gid)
    return pd.Index(out)


def histone_signal(search: Search, symbol_of) -> pd.Series:
    return search.X.reindex(histone_groups(search, symbol_of)).sum(min_count=1)


def gene_mw_kda(search: Search, rule: str = DEFAULT_RULE) -> pd.Series:
    """Molecular weight per gene: the lead protein's MW of the gene's most intense group."""
    a = assignment(search.groups, rule)
    tot = search.X.sum(axis=1)
    a = a.assign(tot=a.group_id.map(tot), mw=a.group_id.map(search.groups.reset_index(drop=True).set_index("group_id").mol_weight_kda))
    return a.sort_values("tot", ascending=False).drop_duplicates("gene").set_index("gene").mw


def copies_per_cell(S: pd.DataFrame, H: pd.Series, mw_kda: pd.Series) -> pd.DataFrame:
    """S genes x samples intensity, H per sample histone signal, MW per gene in kDa."""
    mw = mw_kda.reindex(S.index).astype(float) * 1000.0  # g/mol
    return S.div(H.reindex(S.columns), axis=1).mul(M_DNA_G * N_A / mw, axis=0)


def normalised(value, norm_log, log, base: float = np.e):
    """value x base^(norm_log - log). PROTRIDER writes PROTEIN_LOG2INT / PROTEIN_NORM_LOG2INT in the log of its log_func_name ('log' = natural log by default,
    despite the column names; check the run's config), so the default base is e."""
    return value * np.power(base, np.asarray(norm_log, float) - np.asarray(log, float))


def log_base(full) -> float:
    """Base of PROTRIDER's *_LOG2INT / residual / NULL_* columns: INTENSITY_LOG_BASE when the fork writes it (fork >= 5e0002d), else e (log_func 'log')."""
    if "INTENSITY_LOG_BASE" in full and full["INTENSITY_LOG_BASE"].notna().any():
        return {"e": np.e, "2": 2.0, "10": 10.0}[str(full["INTENSITY_LOG_BASE"].dropna().iloc[0])]
    return np.e


def centred_factor(full) -> np.ndarray:
    """PROTRIDER correction factor centred on the protein's null mean (the autoencoder's per-protein bias):
    b^(normalised - NULL_MEAN - observed); averages to 1 over runs per protein, so ppm / copies keep their level."""
    b = log_base(full)
    return np.power(b, (full["PROTEIN_NORM_LOG2INT"] - full["NULL_MEAN"] - full["PROTEIN_LOG2INT"]).to_numpy(float))


def centred_log2fc(full) -> np.ndarray:
    """Fold change centred on the protein's null mean, in log2: shares z's sign. PROTEIN_LOG2FC_CENTRED when present (fork >= 5e0002d)."""
    if "PROTEIN_LOG2FC_CENTRED" in full:
        return full["PROTEIN_LOG2FC_CENTRED"].to_numpy(float)
    return ((full["PROTEIN_RESIDUAL"] - full["NULL_MEAN"]) * np.log(log_base(full)) / np.log(2)).to_numpy(float)  # base b -> log2


def _selftest():
    S = pd.DataFrame({"s1": [2.0, 1.0]}, index=["A", "B"]); H = pd.Series({"s1": 1.0}); mw = pd.Series({"A": 50.0, "B": 100.0})
    c = copies_per_cell(S, H, mw)
    assert np.isclose(c.loc["A", "s1"] / c.loc["B", "s1"], 4.0)  # twice the mass signal, half the MW
    assert np.isclose(c.loc["A", "s1"], 2.0 * M_DNA_G * N_A / 50000.0)
    assert CORE_HISTONE.search("H4C1") and CORE_HISTONE.search("HIST1H2BK") and CORE_HISTONE.search("H3-3A") and not CORE_HISTONE.search("H1-2")
    F = pd.DataFrame({"PROTEIN_NORM_LOG2INT": [1.0], "NULL_MEAN": [0.5], "PROTEIN_LOG2INT": [0.5], "PROTEIN_RESIDUAL": [1.0]})
    assert np.isclose(centred_factor(F)[0], 1.0)
    assert np.isclose(centred_log2fc(F)[0], 0.5 / np.log(2))
    assert np.isclose(normalised(10.0, 3.0, 2.0, base=2.0), 20.0) and np.isclose(normalised(10.0, 1.0, 0.0), 10.0 * np.e)


if __name__ == "__main__":
    _selftest(); print("ok")


def common_scale(W: pd.DataFrame, exclude: set | None = None, mask: pd.DataFrame | None = None, min_detected: float = 0.9) -> tuple[pd.DataFrame, pd.Series]:
    """One common scale for all runs (port of the cowrd IMDhub v2.3b step, owner 2026-12-14): divide each run by 2^(median log2 ratio to the
    protein's cohort median) over a fixed reference set: proteins detected in >= min_detected of the runs, minus `exclude` (OXPHOS / ribosome),
    with `mask` cells (e.g. mix-mate flags) left out. Removes per-run denominators (histone sum, iBAQ total); the cohort level is kept.
    W: genes x runs, linear (ppm or copies). Returns (rescaled W, per-run log2 offset)."""
    L = np.log2(W.where(W > 0))
    ref = L.index[(L.notna().mean(axis=1) >= min_detected) & ~L.index.isin(list(exclude or ()))]
    X = L.loc[ref]
    if mask is not None:
        X = X.where(~mask.reindex(index=ref, columns=X.columns).fillna(False).astype(bool))
    off = X.sub(X.median(axis=1), axis=0).median()
    return W / np.power(2.0, off), off
