"""Full and clinical result tables (layer B join).

Full table: one row per (sample, gene) of the matrix, INCLUDING cells without a value (they carry detection and missing-value columns with empty
statistics). It joins: the caller summary (original PROTRIDER_* columns kept unchanged, plus lower_snake copies), detection x of n, missing-value
flags, absolute units (ppm, copies; raw and common scale), gene meta, call flags (mix-centred z, mix-mate, stability), sample QC and the sample
sheet's technical context. Clinical table: the short, exact subset a clinician reads, with x-of-n and k-of-n in words.

Definitions:
  fc_pct          fold change as % change: 100 x (2^log2fc - 1) (-60 = 60 % left lost; +50 = 50 % gained)
  call_level      genome-wide (padj < 0.1 and |z| >= 2), nominal (|z| >= 1.96, not genome-wide), none
  rank_in_sample  rank of the cell's p among the sample's genes (1 = smallest p); rank_in_gene: among the gene's samples
  abundance_class molar ppm < 1 / 1-10 / 10-100 / >= 100 (losses of low-abundance proteins are harder to detect)
  protein_qc_low  the gene's value comes from an isoform-ambiguous group (TMT gene meta) or from several groups
"""
from __future__ import annotations

import numpy as np
import pandas as pd

CONTEXT = ("mix", "plex", "batch_run", "channel", "tmt_label", "is_bridge")


def _long(W: pd.DataFrame | None, name: str) -> pd.DataFrame | None:
    if W is None or W.empty:
        return None
    return W.rename_axis(index="gene", columns="sample_id").stack(future_stack=True).rename(name).reset_index()


def full_table(detection: pd.DataFrame, mnar: pd.DataFrame, summary: pd.DataFrame, sheet: pd.DataFrame, *,
               ppm: pd.DataFrame | None = None, copies: pd.DataFrame | None = None, ppm_common: pd.DataFrame | None = None,
               copies_common: pd.DataFrame | None = None, gene_meta: pd.DataFrame | None = None, qc: pd.DataFrame | None = None,
               detect: pd.DataFrame | None = None, caller: str = "PROTRIDER") -> pd.DataFrame:
    key = ["gene", "sample_id"]
    t = detection.merge(mnar, on=key, how="left")
    s = summary.rename(columns={"sampleID": "sample_id", "proteinID": "gene"})
    s["sample_id"], s["gene"] = s.sample_id.astype(str), s.gene.astype(str)
    t["sample_id"], t["gene"] = t.sample_id.astype(str), t.gene.astype(str)
    t = t.merge(s, on=key, how="left")
    num = lambda c: pd.to_numeric(t[c], errors="coerce") if c in t else pd.Series(np.nan, index=t.index)  # noqa: E731
    t["caller"] = caller
    t["z"], t["log2fc"], t["p"], t["padj"] = num("PROTEIN_ZSCORE"), num("PROTEIN_LOG2FC"), num("PROTEIN_PVALUE"), num("PROTEIN_PADJ")
    t["fc_pct"] = 100 * (np.power(2.0, t.log2fc) - 1)
    gw = (t.padj < 0.1) & (t.z.abs() >= 2)
    t["call_level"] = np.select([gw, t.z.abs() >= 1.96], ["genome-wide", "nominal"], "none")
    t.loc[t.z.isna(), "call_level"] = pd.NA
    t["rank_in_sample"] = t.groupby("sample_id").p.rank(method="min")
    t["n_in_sample"] = t.groupby("sample_id").p.transform("count")
    t["rank_in_gene"] = t.groupby("gene").p.rank(method="min")
    t["n_in_gene"] = t.groupby("gene").p.transform("count")
    for W, name in ((ppm, "ppm"), (copies, "copies_per_cell"), (ppm_common, "ppm_common"), (copies_common, "copies_per_cell_common")):
        L = _long(W, name)
        if L is not None:
            L["gene"], L["sample_id"] = L.gene.astype(str), L.sample_id.astype(str)
            t = t.merge(L, on=key, how="left")
    if "ppm" in t:
        t["abundance_class"] = pd.cut(t.ppm, [-np.inf, 1, 10, 100, np.inf], right=False, labels=["< 1 ppm", "1-10 ppm", "10-100 ppm", ">= 100 ppm"]).astype(object)
    if gene_meta is not None:
        g = gene_meta.reset_index() if "gene" not in gene_meta else gene_meta
        g = g.assign(gene=g.gene.astype(str))
        # a merged cohort lists the value of every search ("False;True", "1;2"): low quality in one search is enough
        amb = g["isoform_ambiguous"].astype(str).str.upper().str.contains("TRUE") if "isoform_ambiguous" in g else pd.Series(False, index=g.index)
        n = g["n_groups"].astype(str).str.split(";").map(lambda v: max(pd.to_numeric(pd.Series(v), errors="coerce").fillna(1))) if "n_groups" in g else 1
        g = g.assign(protein_qc_low=amb | (n > 1))
        t = t.merge(g[["gene", "protein_qc_low"] + [c for c in ("group_ids", "n_groups", "isoform_ambiguous", "gene_assignment_rule") if c in g]], on="gene", how="left")
    if qc is not None:
        q = qc[["sample_id", "qc_status", "qc_reasons"]].rename(columns={"qc_status": "sample_qc", "qc_reasons": "sample_qc_reasons"})
        t = t.merge(q.assign(sample_id=q.sample_id.astype(str)), on="sample_id", how="left")
    if detect is not None:
        dc = [c for c in detect.columns if c.startswith("detect_p")]
        t = t.merge(detect.rename(columns={"ensembl_gene_id": "gene"})[["gene", *dc]], on="gene", how="left")
        t.loc[t.z.isna(), dc] = np.nan                       # not tested in this sample: nothing could have been called
    sh = sheet.set_index("sample_id")
    for c in CONTEXT:
        if c in sh:
            t[c] = t.sample_id.map(sh[c].astype(str))
    return t


def _xofn(x, n):
    return np.where(pd.isna(x) | pd.isna(n), "", pd.Series(x).astype("Int64").astype(str) + " of " + pd.Series(n).astype("Int64").astype(str))


def clinical_table(t: pd.DataFrame) -> pd.DataFrame:
    none = pd.Series(np.nan, index=t.index)
    c = pd.DataFrame({"sample_id": t.sample_id, "gene": t.gene, "caller": t.caller, "z": t.z.round(2), "fc_pct": t.fc_pct.round(1),
                      "p": t.p, "padj": t.padj, "call_level": t.call_level,
                      "rank_in_sample": _xofn(t.rank_in_sample, t.n_in_sample), "rank_in_gene": _xofn(t.rank_in_gene, t.n_in_gene),
                      "detected_here": t.detected, "detected_in_mix": _xofn(t.get("n_detected_mix", none), t.get("n_samples_mix", none)),
                      "detected_overall": _xofn(t.n_detected, t.n_samples), "mnar_flag": t.get("mnar_flag"), "mnar_reason": t.get("mnar_reason")})
    for col in ("ppm", "abundance_class", "copies_per_cell", "copies_per_cell_common", "call_stable", "mixmate_shared", "sample_qc", "protein_qc_low",
                "detect_p50", "detect_p75"):
        if col in t:
            c[col] = t[col].round(3) if col.startswith("detect_p") else t[col]
    return c
