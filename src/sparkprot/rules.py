"""Gene-assignment rules: protein groups -> gene-level matrix (the PROTRIDER input), and the merge of several searches.

Ported from cowrd Scripts/proteomics/build_protein_matrices.py (`build_one`, 2026-10-20); same rules, same names, same arithmetic.
Default = lead_gene_min2_peptides: it beat the legacy all-genes rule under all nine outlier callers tested
(cowrd docs/pipelines/protein/PROTEOMICS_CALLER_ROBUSTNESS_2026-10-21.md; median causal rank 35 vs 63 under PROTRIDER).

  legacy_all_genes          every gene named in "Protein IDs" gets the full group intensity
  majority_ids              genes named in "Majority protein IDs", full intensity each
  lead_gene                 lead protein only (first Ensembl member of the group = MaxQuant's best supported)
  split_by_unique_peptides  group intensity split over its genes in proportion to unique peptides (equally if none)
  lead_gene_min2_peptides   lead_gene, minus "only identified by site" groups and groups with < 2 razor + unique peptides
  single_gene_groups        only groups that name exactly one gene
Contaminant and reverse groups are removed before any rule. Missing = not detected (NaN); a gene's value = sum of its groups' weighted intensities.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
import scipy.sparse as sp

from .io_maxquant import parse_members
from .schema import Search

RULES = ["legacy_all_genes", "majority_ids", "lead_gene", "split_by_unique_peptides", "lead_gene_min2_peptides", "single_gene_groups"]
DEFAULT_RULE = "lead_gene_min2_peptides"


def clean_groups(groups: pd.DataFrame) -> pd.DataFrame:
    return groups[~(groups.is_contaminant | groups.is_reverse)]


def assignment(groups: pd.DataFrame, rule: str = DEFAULT_RULE) -> pd.DataFrame:
    """Long table (group_id, gene, weight, n_genes_in_group) of the rule on the clean groups."""
    if rule not in RULES:
        raise ValueError(f"unknown rule {rule}; one of {RULES}")
    g = clean_groups(groups)
    rows = []
    ru = g.get("peptide_counts_razor_unique", pd.Series("", index=g.index))
    un = g.get("peptide_counts_unique", pd.Series("", index=g.index))
    for gid, ids, maj, cru, cu, site, nru in zip(g.group_id, g.protein_ids, g.majority_protein_ids, ru, un,
                                                 g.only_by_site, g.get("n_razor_unique_peptides", pd.Series(0, index=g.index)).fillna(0)):
        ta = parse_members(ids, cru, cu)
        if not ta:
            continue
        genes = list(dict.fromkeys(t[2] for t in ta))
        lead, ng = ta[0][2], len(genes)
        if rule == "legacy_all_genes":
            rows += [(gid, x, 1.0, ng) for x in genes]
        elif rule == "majority_ids":
            rows += [(gid, x, 1.0, ng) for x in dict.fromkeys(t[2] for t in parse_members(maj))]
        elif rule == "lead_gene":
            rows.append((gid, lead, 1.0, ng))
        elif rule == "lead_gene_min2_peptides":
            if not site and nru >= 2:
                rows.append((gid, lead, 1.0, ng))
        elif rule == "single_gene_groups":
            if ng == 1:
                rows.append((gid, lead, 1.0, ng))
        else:  # split_by_unique_peptides
            uq = {x: max(t[4] for t in ta if t[2] == x) for x in genes}
            tot = sum(uq.values())
            rows += [(gid, x, uq[x] / tot if tot > 0 else 1.0 / ng, ng) for x in genes]
    return pd.DataFrame(rows, columns=["group_id", "gene", "weight", "n_genes_in_group"])


def weights(groups: pd.DataFrame, rule: str = DEFAULT_RULE):
    """Sparse genes x groups weight matrix W (columns in groups' order) and the gene index."""
    a = assignment(groups, rule)
    genes, gi = np.unique(a.gene.to_numpy(), return_inverse=True)
    pos = pd.Series(np.arange(len(groups)), index=groups.group_id.to_numpy())
    W = sp.csr_matrix((a.weight.to_numpy(), (gi, pos.loc[a.group_id].to_numpy())), shape=(len(genes), len(groups)))
    return W, pd.Index(genes, name="gene")


def gene_matrix(search: Search, rule: str = DEFAULT_RULE, values: pd.DataFrame | None = None) -> pd.DataFrame:
    """genes x samples: W @ values (default the reporter intensity); a gene with no detected group in a sample is NaN."""
    V = search.X if values is None else values
    V = V.reindex(search.groups.index)
    W, genes = weights(search.groups, rule)
    det = (W != 0).astype(float) @ V.notna().to_numpy(float) > 0
    M = W @ np.nan_to_num(V.to_numpy(float))
    return pd.DataFrame(np.where(det, M, np.nan), index=genes, columns=V.columns)


def gene_meta(search: Search, rule: str = DEFAULT_RULE) -> pd.DataFrame:
    """Per gene: its groups (';'), how many, isoform_ambiguous (a contributing group names > 1 gene), rule."""
    a = assignment(search.groups, rule)
    m = a.groupby("gene").agg(group_ids=("group_id", ";".join), n_groups=("group_id", "size"), max_genes=("n_genes_in_group", "max"))
    m["isoform_ambiguous"] = m.pop("max_genes") > 1
    m["gene_assignment_rule"] = rule
    m.insert(0, "search_id", search.search_id)
    return m


def merge_first_wins(mats: list[pd.DataFrame]) -> tuple[pd.DataFrame, pd.Series]:
    """Join per-search gene matrices; a sample takes its values from the FIRST search that carries it (order = list order).
    Returns the matrix and sample -> index of the source search."""
    out, src = None, {}
    for i, M in enumerate(mats):
        new = [c for c in M.columns if c not in src]
        src.update({c: i for c in new})
        if new:
            out = M[new] if out is None else out.join(M[new], how="outer")
    return out, pd.Series(src, name="search_index")
