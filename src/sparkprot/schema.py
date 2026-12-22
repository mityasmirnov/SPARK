"""Common SPARK schema: what every search-engine adapter returns.

In memory a search is a `Search`:
  groups  one row per protein group (columns GROUP_COLS; engine names kept in `groups.attrs["source_columns"]`)
  X       reporter intensity, groups x samples (index = group_id, columns = sample_id); NaN = not detected (0 is read as missing)
  ms1     optional MS1 iBAQ per run_label (mix), groups x run_label
On disk the long `quant` table is X melted (write_long); Parquet + <file>.columns.json.
"""
from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path

import pandas as pd

SAMPLE_COLS = ["sample_id", "run_label", "channel"]  # required
SAMPLE_OPTIONAL = ["search_id", "mix", "tmt_label", "plex", "batch_run", "is_bridge", "exclude", "exclude_reason", "condition", "sex", "peptides", "search_format", "is_pool"]

GROUP_COLS = {
    "group_id": "engine group id",
    "protein_ids": "all member protein ids (';'-separated, as the engine gives them)",
    "majority_protein_ids": "majority protein ids",
    "n_peptides": "peptides of the group",
    "n_unique_peptides": "unique peptides",
    "n_razor_unique_peptides": "razor + unique peptides",
    "peptide_counts_razor_unique": "per-member razor + unique peptide counts (';'-separated)",
    "peptide_counts_unique": "per-member unique peptide counts (';'-separated)",
    "sequence_coverage_pct": "sequence coverage [%]",
    "ms2_count": "MS/MS count",
    "mol_weight_kda": "molecular weight of the lead protein [kDa]",
    "q_value": "protein identification q-value",
    "score": "engine score (MaxQuant Andromeda)",
    "ibaq_peptides": "theoretically observable peptides (iBAQ denominator)",
    "is_contaminant": "potential contaminant",
    "is_reverse": "decoy (reverse) hit",
    "only_by_site": "only identified by a modification site",
}


@dataclass
class Search:
    search_id: str
    groups: pd.DataFrame
    X: pd.DataFrame
    ms1: pd.DataFrame | None = None
    meta: dict = field(default_factory=dict)


def validate_samples(sheet: pd.DataFrame) -> pd.DataFrame:
    """Check the sample sheet; return it with stripped text, blanks as missing values and bool flags."""
    miss = [c for c in SAMPLE_COLS if c not in sheet]
    if miss:
        raise ValueError(f"sample sheet lacks {miss}")
    s = pd.DataFrame({c: _text(sheet[c]) for c in sheet})
    s[SAMPLE_COLS] = s[SAMPLE_COLS].fillna("")          # an empty run_label is a search with one unnamed experiment
    if s.sample_id.eq("").any():
        raise ValueError("empty sample_id")
    dup = s.sample_id[s.sample_id.duplicated()]
    if len(dup):
        raise ValueError(f"duplicated sample_id: {len(dup)} rows")
    for c in ["is_bridge", "is_pool", "exclude"]:
        if c in s:
            s[c] = s[c].str.upper().isin(["TRUE", "1", "YES"])
    return s


def _text(v: pd.Series) -> pd.Series:
    t = v.astype(object).where(v.notna(), None).map(lambda x: str(x).strip() or None, na_action="ignore")
    return t.astype(object).where(t.notna(), None)


def label(sheet: pd.DataFrame, column: str, ids, own: bool = False) -> pd.Series:
    """The samples' text in an optional sheet column (mix, plex, family ...); missing when the column, the sample or the entry is missing.
    own=True: such samples get a label of their own instead, so they are never grouped with each other."""
    v = sheet.set_index("sample_id")[column] if column in sheet else pd.Series(dtype=object)
    v = _text(v.reindex(ids))
    return v.where(v.notna(), [f"\0{i}" for i in v.index]) if own else v


def write_table(df: pd.DataFrame, path, dictionary: dict | None = None):
    """Parquet (or TSV / TSV.GZ by suffix) plus <path>.columns.json."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.suffix == ".parquet":
        df.to_parquet(path, index=False)
    else:
        df.to_csv(path, sep="\t", index=False)
    if dictionary is not None:
        Path(str(path) + ".columns.json").write_text(json.dumps({c: dictionary.get(c, "") for c in df.columns}, indent=1) + "\n")


def write_long(search: Search, path):
    """The `quant` table on disk: search_id, group_id, sample_id, reporter_intensity (detected cells only)."""
    q = search.X.rename_axis("group_id").reset_index().melt("group_id", var_name="sample_id", value_name="reporter_intensity").dropna()
    q.insert(0, "search_id", search.search_id)
    write_table(q, path, {"search_id": "search", "group_id": "engine group id", "sample_id": "sample",
                          "reporter_intensity": "corrected reporter intensity (detected cells only)"})
