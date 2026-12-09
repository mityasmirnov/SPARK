"""Id-type detection and cross-matching of any protein / gene id to the id map (owner 2026-12-09: most MS labs use UniProt ids;
SPARK must cross-match UniProt, Ensembl gene / transcript / protein with or without version, HGNC id and symbol, ideally detecting the type).

  detect(values) -> the id type of a column (majority vote over the non-empty values) and the share that matched it
  to_gene(values, maps, kind=None) -> one row per input value: ensembl_gene_id, hgnc_id, symbol, id_type, mapped_via
Protein-group strings (';'-separated) are split and resolved member by member; the FIRST member that maps gives the lead gene
(MaxQuant order = best-supported first), all mapped genes are listed in `genes`.
Symbols resolve approved > previous > alias; an alias shared by several HGNC entries is left unresolved (flagged ambiguous_symbol).
"""
from __future__ import annotations

import re

import pandas as pd

PATTERNS = {  # order matters: first full match wins per value
    "gencode_header": re.compile(r"^ENSP\d{11}(\.\d+)?\|ENST\d{11}"),
    "uniprot_header": re.compile(r"^(sp|tr)\|[A-Z0-9]+(-\d+)?\|"),
    "ensembl_gene": re.compile(r"^ENSG\d{11}(\.\d+)?(_PAR_Y)?$"),
    "ensembl_transcript": re.compile(r"^ENST\d{11}(\.\d+)?$"),
    "ensembl_protein": re.compile(r"^ENSP\d{11}(\.\d+)?$"),
    "uniprot": re.compile(r"^([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})(-\d+)?$"),
    "hgnc_id": re.compile(r"^HGNC:\d+$"),
    "symbol": re.compile(r"^[A-Za-z0-9][A-Za-z0-9\-\.@]*$"),
}


def type_of(value: str) -> str:
    v = str(value).strip().split(";")[0]
    for k, rx in PATTERNS.items():
        if rx.search(v):
            return k
    return "unknown"


def detect(values) -> tuple[str, float]:
    s = pd.Series(values, dtype=str).dropna()
    s = s[(s != "") & ~s.str.startswith(("CON__", "REV__"))]
    if s.empty:
        return "unknown", 0.0
    t = s.map(type_of).value_counts()
    return t.index[0], float(t.iloc[0] / len(s))


def _lookups(maps):
    pr, g, sy = maps["proteins"], maps["genes"], maps["symbols"]
    sy = sy.assign(rank=sy.kind.map({"approved": 0, "previous": 1, "alias": 2}))
    n = sy.groupby(["symbol", "rank"]).hgnc_id.nunique()
    ok = sy.set_index(["symbol", "rank"]).index.map(n) == 1
    sy = sy[ok].sort_values("rank").drop_duplicates("symbol")
    hg2ens = g.dropna(subset=["hgnc_id"]).assign(hgnc_id=lambda x: x.hgnc_id.str.split(";")).explode("hgnc_id").drop_duplicates("hgnc_id").set_index("hgnc_id").ensembl_gene_id
    return {
        "ensembl_gene": dict(zip(g.ensembl_gene_id, g.ensembl_gene_id)),
        "ensembl_transcript": dict(zip(pr.ensembl_transcript_id, pr.ensembl_gene_id)),
        "ensembl_protein": dict(zip(pr.ensembl_protein_id, pr.ensembl_gene_id)),
        "uniprot_iso": dict(zip(pr.uniprot_isoform[pr.uniprot_isoform != ""], pr.ensembl_gene_id[pr.uniprot_isoform != ""])),
        "uniprot": dict(pr.sort_values("uniprot_db").drop_duplicates("uniprot_acc")[["uniprot_acc", "ensembl_gene_id"]].to_numpy()),
        "hgnc_id": hg2ens.to_dict(),
        "symbol": dict(zip(sy.symbol, sy.hgnc_id.map(hg2ens))),
        "ambiguous": set(n[n > 1].index.get_level_values(0)) - set(sy.symbol),
    }


def _one(tok: str, kind: str, L) -> tuple[str, str]:
    t = tok.strip()
    if kind == "gencode_header":
        m = re.search(r"\|(ENSG\d{11})", t)
        return (L["ensembl_gene"].get(m.group(1), m.group(1)), "gencode_header") if m else ("", "")
    if kind == "uniprot_header":
        t, kind = t.split("|")[1], "uniprot"
    if kind in ("ensembl_gene", "ensembl_transcript", "ensembl_protein"):
        return L[kind].get(t.split(".")[0].replace("_PAR_Y", ""), ""), kind
    if kind == "uniprot":
        return (L["uniprot_iso"].get(t) or L["uniprot"].get(t.split("-")[0], "")), "uniprot"
    if kind == "hgnc_id":
        return L["hgnc_id"].get(t, ""), "hgnc_id"
    if kind == "symbol":
        if t in L["ambiguous"]:
            return "", "ambiguous_symbol"
        return (L["symbol"].get(t) or ""), "symbol"
    return "", ""


def to_gene(values, maps: dict, kind: str | None = None) -> pd.DataFrame:
    vals = pd.Series(values, dtype=str)
    kind = kind or detect(vals)[0]
    L = _lookups(maps)
    g = maps["genes"].set_index("ensembl_gene_id")
    rows = []
    for v in vals:
        genes, via = [], ""
        for tok in str(v).split(";"):
            if not tok or tok.startswith(("CON__", "REV__")):
                continue
            ens, how = _one(tok, type_of(tok) if kind in ("uniprot_header", "gencode_header") else kind, L)
            via = via or how
            if ens and ens not in genes:
                genes.append(ens)
        lead = genes[0] if genes else ""
        rows.append((v, lead, ";".join(genes), g.hgnc_id.get(lead, "") if lead else "",
                     (g.hgnc_symbol.get(lead) or g.gene_name.get(lead, "")) if lead else "", kind, via if lead else ("ambiguous_symbol" if via == "ambiguous_symbol" else "unmapped")))
    out = pd.DataFrame(rows, columns=["input", "ensembl_gene_id", "genes", "hgnc_id", "symbol", "id_type", "mapped_via"])
    return out.fillna("")
