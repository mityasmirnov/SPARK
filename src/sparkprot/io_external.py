"""Readers for external (label-free / DIA) protein-group reports into the SPARK schema (schema.Search).

Conventions:
  - every protein group is KEPT; contaminants, reverse hits, only-by-site and q-value are flags (filtering is a separate, reported step: `filter_groups`);
  - X is linear intensity, groups x runs; 0 is read as missing (NaN); nothing is imputed;
  - imputation is an explicit input (`imputed=True` for reports exported with run-wise imputation); a report without any missing value only raises a warning.

Readers:
  read_spectronaut_wide(path)   Spectronaut protein-group report, wide ('[n] <run>.raw.PG.MS2Quantity' or 'PG.Quantity' per run)
  read_diann_pg_matrix(path)    DIA-NN report.pg_matrix.tsv (Protein.Group, Protein.Ids, Genes, then one column per run file)
  read_maxquant_lfq(path)       MaxQuant proteinGroups.txt, 'LFQ intensity <run>' columns
Input files are untrusted downloads: they are read as data only (pandas), never executed.
"""
from __future__ import annotations

import re
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

from .schema import Search

_CON = re.compile(r"CON__|contam|cRAP-|\bcont_", re.I)      # MaxQuant, and the tags of the common DIA contaminant FASTAs
_REV = re.compile(r"REV__|rev_", re.I)


def _finish(groups: pd.DataFrame, X: pd.DataFrame, meta: dict, imputed: bool) -> Search:
    X = X.apply(pd.to_numeric, errors="coerce")
    X = X.where(X > 0)
    groups = groups.reset_index(drop=True)
    groups["group_id"] = groups.group_id.astype(str)
    if groups.group_id.duplicated().any():  # some reports repeat a group string: keep rows apart
        groups["group_id"] = groups.group_id + "#" + groups.groupby("group_id").cumcount().astype(str)
    X.index = groups.group_id.to_numpy()
    groups = groups.set_index("group_id", drop=False)
    for c in ("is_contaminant", "is_reverse", "only_by_site"):
        groups[c] = groups[c].astype(bool) if c in groups else False
    if not imputed and len(X) and X.notna().all().all():
        warnings.warn(f"{meta.get('source')}: no missing values at all; if the report was exported with imputation, read it with imputed=True")
    meta = {**meta, "imputed": bool(imputed), "n_groups": int(len(groups)), "n_samples": int(X.shape[1])}
    return Search(str(meta.get("source")), groups, X, None, meta)


def read_spectronaut_wide(path, quant_suffix=("PG.MS2Quantity", "PG.Quantity"), imputed: bool = False) -> Search:
    d = pd.read_csv(path, sep=None, engine="python") if str(path).removesuffix(".gz").endswith((".tsv", ".txt", ".xls")) else pd.read_csv(path, low_memory=False)
    d.columns = [re.sub(r"^[A-Z]: ", "", c) for c in d.columns]  # 'T: PG.Genes' -> 'PG.Genes'
    qc = next((q for x in quant_suffix if (q := [c for c in d.columns if c.endswith(x)])), [])      # a report may hold several quantities: the first one listed
    if not qc:
        raise ValueError(f"{path}: no run quantity columns ({quant_suffix})")
    runs = [re.sub(r"^\W*\[?\d+\]\s*", "", c).split(".raw")[0].split(".PG.")[0] for c in qc]  # "[12] run.raw.PG.Quantity" -> "run"
    pg = d["PG.ProteinGroups"].astype(str)
    pep = [c for c in d.columns if c.endswith("PG.NrOfStrippedSequencesUsedForQuantification")]
    groups = pd.DataFrame({"group_id": pg, "protein_ids": d.get("PG.UniProtIds", pg).astype(str),
                           "genes": d.get("PG.Genes", pd.Series([""] * len(d))).fillna("").astype(str),
                           "q_value": pd.to_numeric(d.get("PG.Qvalue", pd.Series([np.nan] * len(d))), errors="coerce"),
                           "is_contaminant": pg.str.contains(_CON), "is_reverse": pg.str.contains(_REV),
                           "n_peptides": d[pep].apply(pd.to_numeric, errors="coerce").median(axis=1) if pep else np.nan})
    X = d[qc].copy(); X.columns = runs
    return _finish(groups, X, {"engine": "Spectronaut", "quant": qc[0].split(".raw.")[-1], "source": Path(path).name}, imputed)


def read_diann_pg_matrix(path, imputed: bool = False) -> Search:
    d = pd.read_csv(path, sep="\t", low_memory=False)
    ann = [c for c in ("Protein.Group", "Protein.Ids", "Protein.Names", "Genes", "First.Protein.Description", "N.Sequences", "N.Proteotypic.Sequences") if c in d]
    if "Protein.Group" not in d:
        raise ValueError(f"{path}: not a DIA-NN pg_matrix (no Protein.Group column)")
    runs = [c for c in d.columns if c not in ann]
    pg = d["Protein.Group"].astype(str)
    groups = pd.DataFrame({"group_id": pg, "protein_ids": d.get("Protein.Ids", pg).astype(str), "genes": d.get("Genes", pd.Series([""] * len(d))).fillna("").astype(str),
                           "q_value": np.nan,  # pg_matrix is already filtered at the run-level q-value chosen in DIA-NN
                           "is_contaminant": pg.str.contains(_CON), "is_reverse": pg.str.contains(_REV),
                           "n_peptides": pd.to_numeric(d.get("N.Sequences", pd.Series([np.nan] * len(d))), errors="coerce")})
    X = d[runs].copy(); X.columns = [Path(str(c).replace("\\", "/")).name.rsplit(".", 1)[0] for c in runs]  # run file path -> run name
    return _finish(groups, X, {"engine": "DIA-NN", "quant": "PG.MaxLFQ (pg_matrix)", "source": Path(path).name}, imputed)


def read_maxquant_lfq(path, imputed: bool = False) -> Search:
    d = pd.read_csv(path, sep="\t", low_memory=False)
    lc = [c for c in d.columns if c.startswith("LFQ intensity ")]
    if not lc:
        raise ValueError(f"{path}: no 'LFQ intensity' columns")
    flag = lambda c: d[c].astype(str).eq("+") if c in d else pd.Series(False, index=d.index)  # noqa: E731
    if "Gene names" not in d and "Fasta headers" in d:      # UniProt headers carry the symbol as GN=
        d["Gene names"] = d["Fasta headers"].fillna("").astype(str).str.findall(r"\bGN=([^\s;]+)").str.join(";")
    groups = pd.DataFrame({"group_id": d["id"].astype(str) if "id" in d else d["Protein IDs"].astype(str),
                           "protein_ids": d.get("Majority protein IDs", d["Protein IDs"]).astype(str),
                           "genes": d.get("Gene names", pd.Series([""] * len(d))).fillna("").astype(str),
                           "q_value": pd.to_numeric(d.get("Q-value", pd.Series([np.nan] * len(d))), errors="coerce"),
                           "is_contaminant": flag("Potential contaminant"), "is_reverse": flag("Reverse"), "only_by_site": flag("Only identified by site"),
                           "n_peptides": pd.to_numeric(d.get("Razor + unique peptides", pd.Series([np.nan] * len(d))), errors="coerce")})
    X = d[lc].copy(); X.columns = [c[len("LFQ intensity "):] for c in lc]
    return _finish(groups, X, {"engine": "MaxQuant", "quant": "LFQ", "source": Path(path).name}, imputed)


def filter_groups(search: Search, q_max: float = 0.01, min_peptides: float | None = None) -> tuple[Search, dict]:
    """Drop contaminants, reverse hits, only-by-site groups, q_value > q_max (when present) and, optionally, groups with fewer than min_peptides.
    Returns the filtered search and the counts removed per reason (for the QC report)."""
    g = search.groups
    reasons = {"contaminant": g.is_contaminant, "reverse": g.is_reverse, "only_by_site": g.only_by_site,
               f"q_value>{q_max}": g.q_value.notna() & (g.q_value > q_max)}
    if min_peptides is not None:
        reasons[f"peptides<{min_peptides}"] = g.n_peptides.notna() & (g.n_peptides < min_peptides)
    drop = np.zeros(len(g), bool)
    counts = {}
    for k, m in reasons.items():
        m = m.to_numpy(bool); counts[k] = int((m & ~drop).sum()); drop |= m
    keep = g.index[~drop]
    out = Search(search.search_id, g.loc[keep], search.X.loc[keep], search.ms1, {**search.meta, "filtered": counts})
    return out, counts


def lead_gene(search: Search) -> pd.Series:
    """Gene symbol per group: the first symbol of the group's gene list (';'-separated); '' when none."""
    return search.groups.genes.str.split(";").str[0].fillna("").rename("gene")


def gene_matrix_by_symbol(search: Search) -> pd.DataFrame:
    """Genes x runs: groups summed by lead gene symbol (groups without a gene are dropped). Map symbols to Ensembl with sparkprot.ids when needed."""
    g = lead_gene(search)
    if g.eq("").all():
        raise ValueError(f"no protein group of {search.meta.get('source', 'the report')} has a gene symbol: export the gene column (Genes / PG.Genes / Gene names)")
    X = search.X[g.to_numpy() != ""]
    return X.groupby(g[g != ""].to_numpy()).sum(min_count=1)
