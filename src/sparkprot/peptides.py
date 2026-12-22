"""Peptide-level outliers.

  read_peptides   MaxQuant peptides.txt -> gene-unique peptides x samples (corrected reporter intensity; reverse hits and contaminants removed;
                  key "GENE:SEQUENCE"; a peptide counts only when its protein list maps to exactly one gene: Ensembl gene ids from the FASTA
                  headers, else MaxQuant's "Gene names").
  (PROTRIDER is fitted on this matrix by the pipeline, as on the gene matrix.)
  combine         peptide z minus its median in the sample's TMT mix, normal two-sided p,
                  BY over peptides per sample (detail table); per gene the Simes combination over its tested peptides with the z of the peptide
                  with the smallest p, BY over genes per sample (gene table, PROTRIDER summary columns, call at padj < 0.1).
"""
from __future__ import annotations

import re

import numpy as np
import pandas as pd

from .call_flags import batch_of, centre_on_batch
from .fdr import adjust
from .io_maxquant import reporter_column

RXG = re.compile(r"\|(ENSG\d+)(?:\.\d+)?(?:_(?:\d+|PAR_Y))?\|")


def _genes(proteins: str, gene_names: str) -> list[str]:
    g = list(dict.fromkeys(RXG.findall(proteins or "")))
    if g:
        return g
    return [x for x in dict.fromkeys((gene_names or "").split(";")) if x]


def read_peptides(path, samples: pd.DataFrame) -> pd.DataFrame:
    """Gene-unique peptide matrix (index 'gene' = GENE:SEQUENCE, columns = sample_id, NaN = not quantified)."""
    s = samples
    col2sample = {reporter_column(c, r): x for x, c, r in zip(s.sample_id, s.channel.astype(str), s.run_label.astype(str))}
    head = pd.read_csv(path, sep="\t", nrows=0).columns
    chans = [c for c in head if c in col2sample]
    if not chans:
        raise ValueError("no reporter columns of the sample sheet in peptides.txt")
    use = ["Sequence", "Proteins", "Reverse", "Potential contaminant"] + (["Gene names"] if "Gene names" in head else []) + chans
    pep = pd.read_csv(path, sep="\t", usecols=use, low_memory=False, dtype={"Reverse": str, "Potential contaminant": str})
    pep = pep[~((pep["Reverse"] == "+") | (pep["Potential contaminant"] == "+"))]
    gn = pep["Gene names"].fillna("").astype(str) if "Gene names" in pep else pd.Series("", index=pep.index)
    ng = [_genes(p, g) for p, g in zip(pep["Proteins"].fillna("").astype(str), gn)]
    one = np.array([len(g) == 1 for g in ng])
    pep = pep[one]
    key = [g[0] for g, o in zip(ng, one) if o]
    X = pep[chans].apply(pd.to_numeric, errors="coerce").fillna(0.0)
    X.index = pd.Index([f"{k}:{q}" for k, q in zip(key, pep["Sequence"])], name="gene")
    X = X.groupby(level=0).sum().rename(columns=col2sample)
    return X.where(X > 0)


def combine(P: pd.DataFrame, Z: pd.DataFrame):
    """P, Z: samples x peptides (GENE:SEQUENCE). Returns genes, Bonferroni-min p, Simes p, z of the best peptide, peptide counts (samples x genes)."""
    genes = P.columns.str.split(":").str[0]
    order = pd.Index(pd.unique(genes))
    pm, ps, zz, nn = (np.full((P.shape[0], len(order)), np.nan) for _ in range(4))
    pv, zv = P.to_numpy(), Z.to_numpy()
    for j, g in enumerate(order):
        idx = np.where(genes == g)[0]
        x = pv[:, idx]
        n = np.sum(~np.isnan(x), axis=1); ok = n > 0
        with np.errstate(invalid="ignore"):
            xs = np.sort(np.where(np.isnan(x), np.inf, x), axis=1)
            k = np.arange(1, x.shape[1] + 1)
            simes = np.min(np.where(np.isfinite(xs), xs * n[:, None] / k, np.inf), axis=1)
        best = np.argmin(np.where(np.isnan(x), np.inf, x), axis=1)
        pm[:, j] = np.where(ok, np.minimum(xs[:, 0] * n, 1), np.nan)
        ps[:, j] = np.where(ok, np.minimum(simes, 1), np.nan)
        zz[:, j] = np.where(ok, zv[np.arange(len(best)), idx[best]], np.nan)
        nn[:, j] = np.where(ok, n, np.nan)
    return order, pm, ps, zz, nn


def peptide_calls(summary: pd.DataFrame, sheet: pd.DataFrame, padj_cutoff: float = 0.1, batch_column: str = "mix", dof: pd.Series | None = None,
                  method: str = "by", sided: str = "two-sided"):
    """PROTRIDER summary on the peptide matrix -> (gene table in PROTRIDER summary columns, peptide detail, qc). Centring as for genes (call_flags)."""
    t, batch = summary, batch_of(summary, sheet, batch_column)
    if batch.notna().any():
        t, _ = centre_on_batch(summary, batch, padj_cutoff, dof, method, sided)
    Zc, P = (t.pivot_table(index="sampleID", columns="proteinID", values=c, aggfunc="first") for c in ("PROTEIN_ZSCORE", "PROTEIN_PVALUE"))
    detail = t.loc[t.PROTEIN_PVALUE.notna(), ["sampleID", "proteinID", "PROTEIN_ZSCORE", "PROTEIN_PVALUE", "PROTEIN_PADJ"]].rename(
        columns={"proteinID": "peptide", "PROTEIN_ZSCORE": "PEPTIDE_ZSCORE_CENTRED", "PROTEIN_PVALUE": "PEPTIDE_PVALUE", "PROTEIN_PADJ": "PEPTIDE_PADJ"}).reset_index(drop=True)
    genes, _pm, ps, zz, nn = combine(P, Zc)
    As = np.vstack([adjust(r, method) for r in ps])
    S = len(Zc.index)
    g = pd.DataFrame({"sampleID": np.repeat(Zc.index, len(genes)), "proteinID": np.tile(np.asarray(genes), S), "PROTEIN_ZSCORE": zz.ravel(),
                      "PROTEIN_PVALUE": ps.ravel(), "PROTEIN_PADJ": As.ravel(), "n_peptides_tested": nn.ravel()})
    g = g[g.PROTEIN_PVALUE.notna()].reset_index(drop=True)
    g["PROTEIN_outlier"] = g.PROTEIN_PADJ < padj_cutoff
    qc = {"samples": int(S), "peptides": int(Zc.shape[1]), "genes": int(len(genes)), "calls": int(g.PROTEIN_outlier.sum()),
          "calls_per_sample_median": float(g.groupby("sampleID").PROTEIN_outlier.sum().median()) if len(g) else 0.0}
    return g, detail, qc
