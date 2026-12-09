"""Protein group -> harmonised members and group annotation, for GENCODE-header and UniProt-header searches alike.

Member ids come from the FASTA header in "Protein IDs":
  GENCODE / Ensembl translation header  ENSP|ENST|ENSG|...      (io_maxquant.parse_members; as the cowrd builder)
  UniProt header                       sp|P12345-2|NAME_HUMAN, tr|A0A...|..., or a bare accession(-isoform)
UniProt members are mapped to Ensembl through the id map (isoform first, then the canonical accession); Ensembl members get their
UniProt accession(s) from the same map. Contaminant (CON__) and decoy (REV__) tokens are skipped.

annotate(groups, maps) -> one row per group: lead_gene, member_genes, n_genes, hgnc_ids, symbols, uniprot_ids, lead_uniprot, isoform_ambiguous
(isoform_ambiguous = the group's members map to more than one gene: the intensity cannot be attributed to one gene with certainty).
"""
from __future__ import annotations

import re

import pandas as pd

from .io_maxquant import RX

UNI = re.compile(r"^(?:sp|tr)\|([A-Z0-9]{6,10}(?:-\d+)?)\||^([OPQ][0-9][A-Z0-9]{3}[0-9](?:-\d+)?|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2}(?:-\d+)?)$")


def members(groups: pd.DataFrame, maps: dict) -> pd.DataFrame:
    """Long table: group_id, pos (member order in "Protein IDs"), ensembl_protein_id, ensembl_gene_id, uniprot (accession or isoform)."""
    pr = maps["proteins"]
    by_iso = pr[pr.uniprot_isoform != ""].drop_duplicates("uniprot_isoform").set_index("uniprot_isoform")
    by_acc = pr.drop_duplicates("uniprot_acc").set_index("uniprot_acc")
    ensp2uni = pr.groupby("ensembl_protein_id").uniprot_acc.first()
    rows = []
    for gid, ids in zip(groups.group_id, groups.protein_ids):
        for pos, tok in enumerate(str(ids).split(";")):
            if tok.startswith(("CON__", "REV__")):
                continue
            m = RX.search(tok)
            if m:
                rows.append((gid, pos, m.group(1), m.group(3), ensp2uni.get(m.group(1), "")))
                continue
            u = UNI.search(tok)
            if not u:
                continue
            acc = u.group(1) or u.group(2)
            hit = by_iso.loc[acc] if acc in by_iso.index else by_acc.loc[acc.split("-")[0]] if acc.split("-")[0] in by_acc.index else None
            rows.append((gid, pos, "" if hit is None else hit.ensembl_protein_id, "" if hit is None else hit.ensembl_gene_id, acc))
    return pd.DataFrame(rows, columns=["group_id", "pos", "ensembl_protein_id", "ensembl_gene_id", "uniprot"])


def annotate(groups: pd.DataFrame, maps: dict) -> pd.DataFrame:
    m = members(groups, maps)
    g = maps["genes"].set_index("ensembl_gene_id")
    m["hgnc_id"] = m.ensembl_gene_id.map(g.hgnc_id).fillna("")
    m["symbol"] = m.ensembl_gene_id.map(g.hgnc_symbol).fillna(m.ensembl_gene_id.map(g.gene_name)).fillna("")

    def uniq(s):
        return ";".join(dict.fromkeys(x for x in s if x))

    a = m.sort_values(["group_id", "pos"]).groupby("group_id").agg(
        lead_gene=("ensembl_gene_id", "first"), member_genes=("ensembl_gene_id", uniq), hgnc_ids=("hgnc_id", uniq),
        symbols=("symbol", uniq), uniprot_ids=("uniprot", uniq), lead_uniprot=("uniprot", "first"))
    a["n_genes"] = a.member_genes.str.count(";").add(1).where(a.member_genes != "", 0)
    a["isoform_ambiguous"] = a.n_genes > 1
    return a.reindex(groups.group_id).rename_axis("group_id").reset_index()
