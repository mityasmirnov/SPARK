"""Run report for MultiQC: outlier calls per sample and caller, from the caller summaries of one search (PROTRIDER summary columns).

One row per sample; one column per caller with the number of calls (PROTEIN_outlier true); plus the share of PROTRIDER calls that are
mix-mate shared when the summary has the flag. Written as MultiQC custom content (table + bar plot of calls per caller).
"""
from __future__ import annotations

from pathlib import Path

import pandas as pd


def read_summary(path) -> pd.DataFrame:
    """A caller summary. Ids stay text: 0001 is not 1."""
    ids = {c: str for c in ("sampleID", "SAMPLE_ID", "proteinID", "geneID")}
    return pd.read_csv(path, sep="," if str(path).endswith((".csv", ".csv.gz")) else "\t", low_memory=False, dtype=ids)


def _calls(path) -> pd.Series:
    t = read_summary(path)
    s = t.rename(columns={"SAMPLE_ID": "sampleID"})
    o = s["PROTEIN_outlier"].astype(str).str.upper().eq("TRUE")
    return o.groupby(s["sampleID"].astype(str)).sum()


def calls_table(summaries: dict[str, str]) -> pd.DataFrame:
    T = pd.DataFrame({name: _calls(p) for name, p in summaries.items()}).fillna(0).astype(int)
    if "PROTRIDER" in summaries and "mixmate_shared" in pd.read_csv(summaries["PROTRIDER"], nrows=0):
        f = read_summary(summaries["PROTRIDER"])
        call = f["PROTEIN_outlier"].astype(str).str.upper().eq("TRUE")
        sh = f["mixmate_shared"].astype(str).str.upper().eq("TRUE") & call
        T["PROTRIDER calls shared with mix-mates"] = sh.groupby(f["sampleID"].astype(str)).sum().reindex(T.index).fillna(0).astype(int)
    T.index.name = "Sample"
    return T


def write_mqc(T: pd.DataFrame, out: str) -> None:
    head = ("# id: 'spark_calls_per_sample'\n# section_name: 'Outlier calls per sample'\n"
            "# description: 'Number of genes called per sample by each caller run (padj below the caller threshold). Mix-mate shared calls are flagged, never removed.'\n"
            "# plot_type: 'table'\n")
    with open(out, "w") as fh:
        fh.write(head); T.to_csv(fh, sep="\t")
    bar = Path(out).with_name(Path(out).name.replace("_mqc.tsv", "_bar_mqc.tsv"))
    with open(bar, "w") as fh:
        fh.write("# id: 'spark_calls_bar'\n# section_name: 'Outlier calls per caller'\n# description: 'Calls per sample, one bar per sample, one colour per caller.'\n# plot_type: 'bargraph'\n# pconfig:\n#     cpswitch: false\n#     stacking: 'group'\n")
        T[[c for c in T.columns if "shared" not in c]].to_csv(fh, sep="\t")
