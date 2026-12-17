"""Over-representation analysis (ORA) of gene sets, per sample or for any gene list.

ORA: hypergeometric test of the overlap between selected genes and each gene set, against a universe of genes that were TESTED (quantified),
never the genome (DESIGN §3.4). Benjamini-Hochberg over the sets tested for one selection.
GSEA (preranked) runs through fgsea in R as published (modules/local/fgsea); `ranks_per_sample` writes its input from PROTRIDER results.

  read_gmt(path)                          gene sets {name: set(genes)} from a GMT file (name, description, genes...)
  ora(selected, universe, sets, ...)      one table row per gene set
  ora_protrider(summary, sets, ...)       per sample: selected = that sample's outliers (optionally split by direction), universe = genes with a result
  ranks_per_sample(summary)               long table sample, gene, rank statistic (PROTRIDER z) for fgsea
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import hypergeom


def read_gmt(path) -> dict[str, set[str]]:
    sets = {}
    with open(path) as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) >= 3 and p[0]:
                sets[p[0]] = {g for g in p[2:] if g}
    return sets


def _bh(p: np.ndarray) -> np.ndarray:
    p = np.asarray(p, float); n = len(p)
    if n == 0:
        return p
    o = np.argsort(p); q = p[o] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n); out[o] = np.minimum(q, 1.0)
    return out


def ora(selected, universe, sets: dict[str, set[str]], min_size: int = 5, max_size: int = 500) -> pd.DataFrame:
    """Hypergeometric over-representation. Set sizes are counted within the universe; sets outside [min_size, max_size] are skipped."""
    U = set(universe); S = set(selected) & U
    rows = []
    for name, genes in sets.items():
        g = genes & U
        if not (min_size <= len(g) <= max_size):
            continue
        k = len(g & S)
        rows.append((name, len(g), len(S), k, len(g) * len(S) / max(1, len(U)), hypergeom.sf(k - 1, len(U), len(g), len(S)) if k else 1.0,
                     ";".join(sorted(g & S))))
    t = pd.DataFrame(rows, columns=["gene_set", "set_size", "n_selected", "overlap", "expected", "p_value", "overlap_genes"])
    t["fold_enrichment"] = np.where(t.expected > 0, t.overlap / t.expected, np.nan)
    t["p_adjust"] = _bh(t.p_value.to_numpy())
    t.insert(len(t.columns) - 1, "universe_size", len(U))
    return t.sort_values(["p_value", "gene_set"]).reset_index(drop=True)


def _summary_cols(summary: pd.DataFrame) -> pd.DataFrame:
    s = summary.rename(columns={"sampleID": "sample", "proteinID": "gene", "SAMPLE_ID": "sample", "geneID": "gene"})
    s["outlier"] = s.get("PROTEIN_outlier", False).astype(str).str.upper().eq("TRUE")
    s["z"] = pd.to_numeric(s.get("PROTEIN_ZSCORE"), errors="coerce")
    return s


def ora_protrider(summary: pd.DataFrame, sets: dict[str, set[str]], by_direction: bool = True, min_size: int = 5, max_size: int = 500) -> pd.DataFrame:
    """Per sample ORA of the sample's outliers; universe = genes with a z in that sample. by_direction: separate 'down' (z < 0) and 'up' (z > 0) tests."""
    s = _summary_cols(summary)
    out = []
    for sample, d in s.groupby("sample", sort=True):
        tested = d.loc[d.z.notna(), "gene"]
        groups = {"down": d.outlier & (d.z < 0), "up": d.outlier & (d.z > 0)} if by_direction else {"any": d.outlier}
        for direction, m in groups.items():
            if not m.any():
                continue
            t = ora(d.loc[m, "gene"], tested, sets, min_size, max_size)
            t.insert(0, "direction", direction); t.insert(0, "sample", sample)
            out.append(t)
    cols = ["sample", "direction", "gene_set", "set_size", "n_selected", "overlap", "expected", "p_value", "universe_size", "overlap_genes", "fold_enrichment", "p_adjust"]
    return pd.concat(out, ignore_index=True) if out else pd.DataFrame(columns=cols)


def ranks_per_sample(summary: pd.DataFrame) -> pd.DataFrame:
    """sample, gene, stat (PROTRIDER z) for preranked GSEA; genes without z are left out."""
    s = _summary_cols(summary)
    return s.loc[s.z.notna(), ["sample", "gene", "z"]].rename(columns={"z": "stat"}).reset_index(drop=True)
