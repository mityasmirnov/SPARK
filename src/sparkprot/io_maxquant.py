"""MaxQuant reader: proteinGroups.txt -> the SPARK schema (schema.Search).

Ported from cowrd Scripts/proteomics/build_protein_matrices.py (2026-10-20; parse_tokens and the contaminant / reverse / reporter handling of build_one)
and Scripts/proteomics/maxquant_qc.py (column names). Channel -> sample through the sample sheet:
MaxQuant column "Reporter intensity corrected <channel> <run_label>" (or "... <channel>" when the search has one unnamed experiment).
Member proteins are parsed from GENCODE-style FASTA headers (ENSP|ENST|ENSG|...); UniProt FASTAs go through ids.py.
"""
from __future__ import annotations

import re

import numpy as np
import pandas as pd

from .schema import Search

# ENSP|ENST|ENSG(|PAR_Y) from a GENCODE translation header; version suffixes dropped (as the cowrd builder)
RX = re.compile(r"(ENSP\d+)(?:\.\d+)?\|(ENST\d+)(?:\.\d+)?(?:_\d+)?\|(ENSG\d+)(?:\.\d+)?(?:_(?:\d+|PAR_Y))?\|")
PARY = re.compile(r"ENSG\d+\.\d+_PAR_Y")

MQ_COLS = {  # SPARK name -> MaxQuant name
    "group_id": "id",
    "protein_ids": "Protein IDs",
    "majority_protein_ids": "Majority protein IDs",
    "n_peptides": "Peptides",
    "n_unique_peptides": "Unique peptides",
    "n_razor_unique_peptides": "Razor + unique peptides",
    "peptide_counts_razor_unique": "Peptide counts (razor+unique)",
    "peptide_counts_unique": "Peptide counts (unique)",
    "sequence_coverage_pct": "Sequence coverage [%]",
    "ms2_count": "MS/MS count",
    "mol_weight_kda": "Mol. weight [kDa]",
    "q_value": "Q-value",
    "score": "Score",
    "ibaq_peptides": "iBAQ peptides",
    "is_contaminant": "Potential contaminant",
    "is_reverse": "Reverse",
    "only_by_site": "Only identified by site",
}
FLAGS = ["is_contaminant", "is_reverse", "only_by_site"]
REPORTER = "Reporter intensity corrected "
_STR = {"Protein IDs", "Majority protein IDs", "Peptide counts (razor+unique)", "Peptide counts (unique)",
        "Potential contaminant", "Reverse", "Only identified by site"}


def parse_members(ids: str, cnt_ru="", cnt_u="") -> list[tuple]:
    """Ensembl members of a group, in MaxQuant order: (ensp, enst, ensg, n_razor_unique, n_unique). Non-Ensembl tokens (CON__, REV__) are skipped."""
    ru = [int(x) if x.isdigit() else 0 for x in str(cnt_ru).split(";")]
    un = [int(x) if x.isdigit() else 0 for x in str(cnt_u).split(";")]
    out = []
    for i, t in enumerate(str(ids).split(";")):
        m = RX.search(t)
        if not m:
            continue
        g = m.group(3) + ("_PAR_Y" if PARY.search(t) else "")
        out.append((m.group(1), m.group(2), g, ru[i] if i < len(ru) else 0, un[i] if i < len(un) else 0))
    return out


def reporter_column(channel: str, run_label: str) -> str:
    return f"{REPORTER}{channel} {run_label}".rstrip()


def read_protein_groups(path, samples: pd.DataFrame, search_id: str | None = None) -> Search:
    """proteinGroups.txt -> Search with every group (flags kept, nothing filtered) and the sheet's samples found in this file.
    `samples` = validated sheet (schema.validate_samples); rows pinned to another search_id are ignored."""
    sid = search_id or str(path)
    head = pd.read_csv(path, sep="\t", nrows=0).columns
    s = samples
    if "search_id" in s and s.search_id.notna().any():
        s = s[s.search_id.isna() | (s.search_id.astype(str) == sid)]
    col2sample = {reporter_column(c, r): x for x, c, r in zip(s.sample_id, s.channel, s.run_label)}
    chans = [c for c in head if c in col2sample]
    present = {v: k for k, v in MQ_COLS.items() if k != "group_id" and v in head}
    ibaq_runs = [c for c in head if c.startswith("iBAQ ") and c != "iBAQ peptides"]
    use = ["id", *present, *chans, *ibaq_runs]
    pg = pd.read_csv(path, sep="\t", usecols=use, dtype={c: str for c in present if c in _STR}, low_memory=False)
    g = pg.rename(columns={"id": "group_id", **present})[["group_id", *present.values()]].copy()
    g["group_id"] = g.group_id.astype(str)
    for c in FLAGS:
        g[c] = (g[c] == "+") if c in g else False
    for c in ["n_peptides", "n_unique_peptides", "n_razor_unique_peptides", "sequence_coverage_pct", "ms2_count", "mol_weight_kda", "q_value", "score", "ibaq_peptides"]:
        if c in g:
            g[c] = pd.to_numeric(g[c], errors="coerce")
    g = g.set_index("group_id", drop=False)
    g.attrs["source_columns"] = {k: MQ_COLS[k] for k in g.columns if k in MQ_COLS}
    X = pg[chans].apply(pd.to_numeric, errors="coerce")
    X = X.where(X > 0)  # 0 = not detected
    X.index = g.index
    X.columns = [col2sample[c] for c in chans]
    ms1 = None
    if ibaq_runs:
        ms1 = pg[ibaq_runs].apply(pd.to_numeric, errors="coerce")
        ms1 = ms1.where(ms1 > 0)
        ms1.index = g.index
        ms1.columns = [c[len("iBAQ "):] for c in ibaq_runs]
    return Search(sid, g, X, ms1, {"engine": "MaxQuant", "path_name": str(path).split("/")[-1], "n_groups": int(len(g)), "n_samples": len(chans)})

