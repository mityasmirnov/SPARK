"""sparkprot command line: one subcommand per pipeline stage (each Nextflow module calls one).

A search is stored as a directory: groups.parquet, X.parquet (groups x samples), ms1.parquet (optional), meta.json.
Matrices (genes x samples) are Parquet with the row index kept.
"""
from __future__ import annotations

import argparse
import json
import re
from importlib.metadata import version as _pkg_version
from pathlib import Path

import pandas as pd

from . import absq, detection, idmap, mnar, rules
from .io_maxquant import read_protein_groups
from .schema import Search, label, validate_samples, write_table  # noqa: F401


def version() -> str:
    try:
        return _pkg_version("spark-proteomics")
    except Exception:  # running from a source tree without install
        return "0.3.0.dev0"


def read_sheet(path) -> pd.DataFrame:
    sep = "," if str(path).endswith(".csv") else "\t"
    return validate_samples(pd.read_csv(path, sep=sep, dtype=str))


def save_search(s: Search, out):
    out = Path(out); out.mkdir(parents=True, exist_ok=True)
    s.groups.reset_index(drop=True).to_parquet(out / "groups.parquet", index=False)
    s.X.to_parquet(out / "X.parquet")
    if s.ms1 is not None:
        s.ms1.to_parquet(out / "ms1.parquet")
    (out / "meta.json").write_text(json.dumps({"search_id": s.search_id, **s.meta}, indent=1) + "\n")


def load_search(d) -> Search:
    d = Path(d)
    meta = json.loads((d / "meta.json").read_text())
    g = pd.read_parquet(d / "groups.parquet")
    g = g.set_index(g.group_id.astype(str), drop=False)
    X = pd.read_parquet(d / "X.parquet")
    X.index = X.index.astype(str)
    ms1 = pd.read_parquet(d / "ms1.parquet") if (d / "ms1.parquet").exists() else None
    return Search(meta.pop("search_id"), g, X, ms1, meta)


def _matrix_out(M: pd.DataFrame, path):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    M.rename_axis("gene").to_parquet(path)


EXTERNAL_FORMATS = ("spectronaut", "diann", "maxquant_lfq")


def read_external(path, sheet: pd.DataFrame, search_id: str, fmt: str, q_max: float = 0.01) -> Search:
    """Label-free / DIA report -> Search: groups filtered (contaminants, reverse, only-by-site, q-value; counts in meta), runs renamed to the
    sheet's sample_id through run_label (the run name in the report), runs not in the sheet dropped."""
    from . import io_external as ie
    read = {"spectronaut": ie.read_spectronaut_wide, "diann": ie.read_diann_pg_matrix, "maxquant_lfq": ie.read_maxquant_lfq}[fmt]
    s = read(path)
    s, removed = ie.filter_groups(s, q_max=q_max)
    rows = sheet[sheet.search_id.astype(str) == search_id] if "search_id" in sheet else sheet
    run2sample = dict(zip(rows.run_label.astype(str), rows.sample_id))
    keep = [c for c in s.X.columns if c in run2sample]
    if not keep:
        raise ValueError(f"no run of the sample sheet (run_label) found in {path}")
    s.X = s.X[keep].rename(columns=run2sample)
    s.meta.update({"format": fmt, "groups_removed": removed, "search_id": search_id})
    return Search(search_id, s.groups, s.X, None, {k: v for k, v in s.meta.items() if k != "search_id"})


def _format_of(sheet: pd.DataFrame, search_id: str | None) -> str:
    if "search_format" not in sheet:
        return "maxquant_tmt"
    f = sheet.loc[sheet.search_id.astype(str) == str(search_id), "search_format"] if search_id and "search_id" in sheet else sheet.search_format
    f = f.dropna().astype(str).str.strip()
    return f.iloc[0] if len(f) and f.iloc[0] else "maxquant_tmt"


def _included(sheet):
    """Samples marked `exclude` are never read, so no later step sees them."""
    return sheet[~sheet.exclude] if "exclude" in sheet else sheet


def _all_found(sheet, search_id, X, path):
    """Every sample of the sheet must be in the file it is listed for: a typo in run_label would otherwise remove samples without a word."""
    s = sheet[sheet.search_id.isna() | (sheet.search_id == str(search_id))] if search_id and "search_id" in sheet else sheet
    lost = s[~s.sample_id.isin(X.columns)]
    if len(lost):
        what = ", ".join(f"{r.sample_id} (channel '{r.channel}', run_label '{r.run_label}')" for r in lost.head(10).itertuples())
        raise ValueError(f"{len(lost)} of {len(s)} samples are not in {Path(path).name}, or share their channel and run_label with another sample: {what}")


def cmd_read(a):
    sheet = _included(read_sheet(a.samplesheet))
    fmt = _format_of(sheet, a.search_id)
    if fmt in EXTERNAL_FORMATS:
        s = read_external(a.protein_groups, sheet, a.search_id or str(a.protein_groups), fmt)
    else:
        s = read_protein_groups(a.protein_groups, sheet, a.search_id)
        s.meta["format"] = "maxquant_tmt"
    _all_found(sheet, a.search_id, s.X, a.protein_groups)
    save_search(s, a.out)


def cmd_matrix(a):
    s = load_search(a.search)
    if s.meta.get("format", "maxquant_tmt") in EXTERNAL_FORMATS:  # label-free / DIA: groups summed by lead gene symbol
        from .io_external import gene_matrix_by_symbol, lead_gene
        M = gene_matrix_by_symbol(s)
        g = lead_gene(s); g = g[g != ""]
        write_table(pd.DataFrame({"search_id": s.search_id, "group_ids": g.index.to_series().groupby(g.to_numpy()).agg(";".join),
                                  "n_groups": g.groupby(g.to_numpy()).size(), "gene_assignment_rule": "lead_gene_symbol"}).rename_axis("gene").reset_index(), a.meta)
    else:
        M = rules.gene_matrix(s, a.rule)
        write_table(rules.gene_meta(s, a.rule).rename_axis("gene").reset_index(), a.meta)  # keep the gene key (it was dropped before 0.3.0)
    _matrix_out(M, a.out)
    if a.tsv:  # plain-text copy for R steps (limma): genes x samples, linear intensity, empty = missing
        M.rename_axis("gene").to_csv(a.tsv, sep="\t", na_rep="")


def cmd_detection(a):
    write_table(detection.cell_table(pd.read_parquet(a.matrix), read_sheet(a.samplesheet)), a.out)


def cmd_mnar(a):
    write_table(mnar.classify(pd.read_parquet(a.matrix), read_sheet(a.samplesheet), fold=a.fold), a.out)


def _exclude(path):
    return set(pd.read_csv(path, sep="\t", comment="#").ensembl_gene_id)


def cmd_absq(a):
    s = load_search(a.search)
    if s.meta.get("format", "maxquant_tmt") in EXTERNAL_FORMATS:  # no reporter / iBAQ columns: ppm and copies are not defined; empty outputs keep the pipeline uniform
        print(json.dumps({"skipped": "ppm and copies need MaxQuant TMT reporter + iBAQ columns", "format": s.meta.get("format")}))
        for p in [a.ppm, a.copies, *( [str(a.ppm).replace(".parquet", "_common.parquet"), str(a.copies).replace(".parquet", "_common.parquet")] if a.common_exclude else [])]:
            if p:
                _matrix_out(pd.DataFrame(), p)
        return
    ppm = absq.molar_ppm(s, a.rule) if "ibaq_peptides" in s.groups else pd.DataFrame()
    if ppm.empty:
        print(json.dumps({"skipped": "ppm needs MaxQuant's 'iBAQ peptides' column (iBAQ switched on in the search)"}))
    _matrix_out(ppm, a.ppm)
    if a.copies and (a.idmap or a.histones):
        if a.histones:  # fixed core-histone gene list (assets/core_histone_genes.tsv): no id-map download needed
            h = pd.read_csv(a.histones, sep="\t", comment="#")
            sym = dict(zip(h.ensembl_gene_id, h.symbol))
        else:
            g = idmap.load(a.idmap)["genes"]
            sym = dict(zip(g.ensembl_gene_id, g.hgnc_symbol.fillna(g.gene_name)))
        H = absq.histone_signal(s, sym.get)
        C = absq.copies_per_cell(absq.intensity_per_kda(s, a.rule), H)
        _matrix_out(C, a.copies)
        if a.common_exclude:
            _matrix_out(absq.common_scale(C, _exclude(a.common_exclude))[0], str(a.copies).replace(".parquet", "_common.parquet"))
    if a.common_exclude:
        _matrix_out(ppm if ppm.empty else absq.common_scale(ppm, _exclude(a.common_exclude))[0], str(a.ppm).replace(".parquet", "_common.parquet"))


def cmd_idmap(a):
    print(idmap.build(a.out, a.release, a.assembly, a.cache))


def _table_rows(path):
    sep = "," if str(path).endswith(".csv") else "\t"
    return pd.read_csv(path, sep=sep, dtype=str, keep_default_na=False).to_dict("records")


def cmd_complexes(a):
    """Complex scores + mitotyping from per (sample, gene) PROTRIDER results (protrider_summary.csv) or a gene-score table
    (SAMPLE_ID, geneID, PROTEIN_LOG2FC, PROTEIN_ZSCORE, PROTEIN_PVALUE, PROTEIN_outlier)."""
    from .complexes.evidence import run_full_complexes_pipeline, write_evidence_complex_parquet
    rows = _table_rows(a.scores)
    if rows and "sampleID" in rows[0]:  # caller summary -> the library's column names (MixFit: the capped z, as in complex-calls)
        rows = [{**r, "SAMPLE_ID": r["sampleID"], "geneID": r["proteinID"], "PROTEIN_ZSCORE": r.get("PROTEIN_ZSCORE_CAPPED", r["PROTEIN_ZSCORE"])} for r in rows]
    samples = sorted({r["SAMPLE_ID"] for r in rows})
    annot = _table_rows(a.annotation) if a.annotation else [{"SAMPLE_ID": s, "CATEGORY": "", "KNOWN_MUTATION": ""} for s in samples]
    controls = [c for c in a.controls.split(",") if c] if a.controls else samples  # default: the whole cohort is the reference
    res = run_full_complexes_pipeline(long_rows=rows, corum=_table_rows(a.membership), mito_groups=_table_rows(a.mito_groups) if a.mito_groups else None,
                                      gene_to_pathway=_table_rows(a.gene_to_pathway) if a.gene_to_pathway else [], annot=annot, control_samples=controls,
                                      reference_mode=a.reference_mode, min_genes=a.min_genes)
    write_evidence_complex_parquet(res["evidence"], a.out, members=res["members"])
    if a.mitotypes:  # pathway mitotypes per sample as their own table (they are also flattened into the evidence parquet)
        from .complexes.evidence import export_mitotypes_from_evidence_parquet
        export_mitotypes_from_evidence_parquet(a.out, a.mitotypes)
    print(json.dumps({"evidence_rows": len(res["evidence"]), "complex_rows": len(res["complex"]), "mitotype_rows": len(res["mitotype"]), "member_rows": len(res["members"])}))


def _summary(path):
    from .run_summary import read_summary
    return read_summary(path)


def cmd_ora(a):
    from .enrichment import ora, ora_protrider, read_gmt
    sets = read_gmt(a.gmt)
    if a.protrider:
        t = ora_protrider(_summary(a.protrider), sets, by_direction=not a.no_direction, min_size=a.min_size, max_size=a.max_size)
    else:
        rd = lambda f: [x.strip() for x in Path(f).read_text().split() if x.strip()]  # noqa: E731
        t = ora(rd(a.genes), rd(a.universe), sets, a.min_size, a.max_size)
    write_table(t, a.out)
    print(json.dumps({"tests": int(len(t)), "significant_padj_0.05": int((t.p_adjust < 0.05).sum()) if len(t) else 0}))


def cmd_ranks(a):
    from .enrichment import ranks_per_sample
    write_table(ranks_per_sample(_summary(a.protrider)), a.out)


def cmd_complex_calls(a):
    from .complex_calls import call_complexes, mitotypes
    summ = _summary(a.scores)
    sheet = read_sheet(a.samplesheet) if a.samplesheet else None
    plex = label(sheet, "plex", sheet.sample_id) if sheet is not None else None
    plex = plex if plex is not None and plex.notna().any() else None
    failed = set(Path(a.failed).read_text().split()) if a.failed else set()
    t, qc = call_complexes(summ, _summary(a.membership) if not str(a.membership).endswith((".tsv", ".txt")) else pd.read_csv(a.membership, sep="\t", dtype=str),
                           plex=plex, failed=failed, null=a.null)
    write_table(t, a.out)
    if a.mitotypes and a.gene_to_pathway:
        write_table(mitotypes(summ, pd.read_csv(a.gene_to_pathway, sep="," if a.gene_to_pathway.endswith(".csv") else "\t", dtype=str)), a.mitotypes)
    if a.qc:
        Path(a.qc).write_text(json.dumps(qc, indent=1) + "\n")
    print(json.dumps({k: v for k, v in qc.items() if k != "fits"}))


def cmd_qc(a):
    from . import qc
    t, agg = qc.run(pd.read_parquet(a.matrix), read_sheet(a.samplesheet), summary=_summary(a.scores) if a.scores else None,
                    msms=qc.msms_rate(a.maxquant_summary) if a.maxquant_summary else None,
                    identity=pd.read_csv(a.identity, sep="\t", dtype=str) if a.identity else None)
    write_table(t, a.out)
    Path(a.failed).write_text("".join(f"{x}\n" for x in t.loc[t.qc_status == "fail", "sample_id"]))
    if a.mqc:  # MultiQC custom content: one row per sample
        cols = ["sample_id", "qc_status", "qc_reasons", "proteins_quantified", "missing_share_core", "corr_mix", "median_shift_mix", "chrY_score", "sex_expr", "outlier_calls"]
        with open(a.mqc, "w") as fh:
            fh.write("# id: 'spark_proteome_qc'\n# section_name: 'Proteome QC'\n# description: 'Per-sample checks (fail / warn labels; samples are never removed).'\n# plot_type: 'table'\n")
            t[cols].to_csv(fh, sep="\t", index=False)
    Path(a.agg).write_text(json.dumps(agg, indent=1, default=str) + "\n")
    print(json.dumps({k: v for k, v in agg.items() if k != "flags"}, default=str))


def cmd_limma_outlier(a):
    from .limma_outlier import call
    t, qc = call(pd.read_parquet(a.matrix), read_sheet(a.samplesheet), None if a.covariate == "none" else a.covariate, a.max_missing, a.padj)
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    t.to_csv(a.out, index=False)
    if a.qc:
        Path(a.qc).write_text(json.dumps(qc, indent=1) + "\n")
    print(json.dumps(qc))


def cmd_peptides(a):
    from .peptides import read_peptides
    sheet = _included(read_sheet(a.samplesheet))
    if a.search_id and "search_id" in sheet:
        sheet = sheet[sheet.search_id.astype(str) == a.search_id]
    X = read_peptides(a.peptides, sheet)
    _all_found(sheet, None, X, a.peptides)
    _matrix_out(X, a.out)
    print(json.dumps({"peptides": int(X.shape[0]), "genes": int(X.index.str.split(":").str[0].nunique()), "samples": int(X.shape[1])}))


def cmd_peptide_calls(a):
    from .peptides import peptide_calls
    g, d, qc = peptide_calls(_summary(a.scores), read_sheet(a.samplesheet), batch_column=a.batch_column, dof=_dof(a.fit_parameters), **_stat(a))
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    g.to_csv(a.out, index=False); write_table(d, a.detail)
    if a.qc:
        Path(a.qc).write_text(json.dumps(qc, indent=1) + "\n")
    print(json.dumps(qc))


def cmd_impute(a):
    from .impute import impute
    X, mask = impute(pd.read_parquet(a.matrix), a.method, a.floor, a.threads)
    _matrix_out(X, a.out)
    print(json.dumps({"method": a.method, "genes": int(X.shape[0]), "samples": int(X.shape[1]), "imputed_share": round(float(mask.to_numpy().mean()), 4)}))


def protrider_config(path) -> dict:
    """outlier_threshold, pval_adj and pval_sided of a PROTRIDER config, as keywords of the calls recomputed after centring (the last value of a key wins)."""
    names = {"outlier_threshold": "padj_cutoff", "pval_adj": "method", "pval_sided": "sided"}
    out = dict(re.findall(r"""^(outlier_threshold|pval_adj|pval_sided)\s*:\s*['"]?([^\s'"#]+)""", Path(path).read_text(), re.M)) if path else {}
    return {names[k]: float(v) if k == "outlier_threshold" else v for k, v in out.items()}


def _stat(a) -> dict:
    return {**protrider_config(a.config), **({} if a.padj is None else {"padj_cutoff": a.padj})}


def _dof(path):
    """Degrees of freedom per gene of a Student-t PROTRIDER fit (fit_parameters.csv); None for a Gaussian fit."""
    return pd.read_csv(path).set_index("gene").get("degrees_freedom") if path else None


def cmd_call_flags(a):
    from .call_flags import flag
    t = _summary(a.scores)
    if a.measured:                                  # imputed input: a value that was never measured is not an outlier
        W = pd.read_parquet(a.measured); W = W.where(W > 0).stack().dropna()
        t = t[pd.MultiIndex.from_frame(t[["proteinID", "sampleID"]]).isin(W.index)].reset_index(drop=True)
    t, qc = flag(t, read_sheet(a.samplesheet), centre=not a.no_centring, batch_column=a.batch_column, dof=_dof(a.fit_parameters), **_stat(a))
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    t.to_csv(a.out, index=False)
    if a.qc:
        Path(a.qc).write_text(json.dumps(qc, indent=1) + "\n")
    print(json.dumps(qc))


def cmd_qc_external(a):
    from . import io_external as ie
    from .qc_external import identity, run_table, summary
    read = {"spectronaut": ie.read_spectronaut_wide, "diann": ie.read_diann_pg_matrix, "maxquant_lfq": ie.read_maxquant_lfq}[a.format]
    s = read(a.report)
    s, removed = ie.filter_groups(s, q_max=a.q_max)
    runs = pd.read_csv(a.runs, dtype=str) if a.runs else None
    res = {"format": a.format, "groups_removed": removed, **summary(s, runs)}
    if runs is not None:
        res["identity"] = identity(s, runs)
    Path(a.out).write_text(json.dumps(res, indent=1, default=str) + "\n")
    write_table(run_table(s.X), a.runs_out)
    print(json.dumps({k: v for k, v in res.items() if k != "identity"}, default=str))


CALLER_FILES = ((".protrider_calls.csv", "PROTRIDER"), (".mixfit_summary.csv", "MixFit"), (".limma_outlier_summary.csv", "limma one vs rest"),
                (".peptide_gene_summary.csv", "peptide outliers"))


def cmd_run_summary(a):
    from .run_summary import calls_table, write_mqc
    named = {name: f for suffix, name in CALLER_FILES for f in a.files if f.endswith(suffix)}
    T = calls_table(named)
    write_mqc(T, a.out)
    print(json.dumps({"samples": int(len(T)), "callers": list(named), "median_calls": {c: float(T[c].median()) for c in T.columns}}))


def cmd_batch(a):
    from .batch import fit_input
    out, qc = fit_input(pd.read_parquet(a.matrix), read_sheet(a.samplesheet), a.mode, a.batch_column, a.references_per_fit)
    _matrix_out(out, a.out)
    print(json.dumps(qc))


def cmd_tables(a):
    from . import detectability
    from .tables import clinical_table, full_table
    opt = lambda f, rd: rd(f) if f else None  # noqa: E731
    pq_ = lambda f: opt(f, pd.read_parquet)  # noqa: E731
    sheet = read_sheet(a.samplesheet)
    det = pd.read_parquet(a.detection)
    D = None
    if a.detectability:
        coef = detectability.load(a.detectability)
        genes = det.gene.unique()
        d50, d75 = (detectability.detect(genes, a.fit_id, coef, lf)["p"].to_numpy() for lf in (-1.0, -2.0))
        D = pd.DataFrame({"ensembl_gene_id": genes, "detect_p50": d50, "detect_p75": d75})
    t = full_table(det, pd.read_parquet(a.mnar), _summary(a.scores), sheet,
                   ppm=pq_(a.ppm), copies=pq_(a.copies), ppm_common=pq_(a.ppm_common), copies_common=pq_(a.copies_common),
                   gene_meta=opt(a.genes, lambda f: pd.read_csv(f, sep="\t")), qc=opt(a.qc, lambda f: pd.read_csv(f, sep="\t", dtype={"sample_id": str})),
                   detect=D, caller=a.caller)
    write_table(t, a.full); write_table(clinical_table(t), a.clinical)
    print(json.dumps({"cells": int(len(t)), "cells_without_value": int(t.z.isna().sum()), "genome_wide_calls": int((t.call_level == "genome-wide").sum())}))


def cmd_merge(a):
    """Per-search outputs -> one cohort: a sample takes its values from the first search (sheet order) that carries it."""
    sheet = _included(read_sheet(a.samplesheet))
    if {"mix", "search_id"} <= set(sheet):          # the same label for two mixes would pool them in every later step
        s = sheet[sheet["mix"].notna() & sheet["mix"].map(sheet.groupby("mix").search_id.nunique()).gt(1)]
        bad = s[s.duplicated(["mix", "channel"], keep=False)]["mix"].unique()
        if len(bad):
            raise ValueError(f"these mix labels are used for different mixes in several searches; give every mix of a merged cohort its own label: {', '.join(bad[:10])}")
    order = list(dict.fromkeys(sheet.get("search_id", pd.Series(dtype=str)).astype(str)))
    by = lambda files, suffix: {Path(f).name[: -len(suffix)]: f for f in files}  # noqa: E731
    ordered = lambda d: [d[k] for k in order if k in d] + [d[k] for k in d if k not in order]  # noqa: E731
    mats = [pd.read_parquet(f) for f in ordered(by(a.matrices, ".matrix.parquet"))]
    seen = mats[0].index
    for X in mats[1:]:
        if X.shape[0] and len(seen) and not len(seen.intersection(X.index)):
            raise ValueError("the searches share no gene: TMT searches are keyed by Ensembl gene id, label-free ones by symbol; analyse them without --merge_searches")
        seen = seen.union(X.index)
    M, src = rules.merge_first_wins(mats)
    _matrix_out(M, f"{a.prefix}.matrix.parquet")
    M.rename_axis("gene").to_csv(f"{a.prefix}.matrix.tsv.gz", sep="\t", na_rep="")
    G = pd.concat([pd.read_csv(f, sep="\t", dtype=str) for f in ordered(by(a.genes, ".genes.tsv"))], ignore_index=True)
    # one value per gene for the two quality columns (the worse search counts), the other columns list every search
    how = {c: (lambda x: ";".join(dict.fromkeys(v for v in x.dropna() if v))) for c in G.columns.drop("gene")}
    how |= {c: f for c, f in {"isoform_ambiguous": lambda x: str(x.str.upper().eq("TRUE").any()), "n_groups": lambda x: str(int(pd.to_numeric(x, errors="coerce").max()))}.items() if c in how}
    G.groupby("gene", sort=False).agg(how).reindex(M.index).rename_axis("gene").reset_index().to_csv(f"{a.prefix}.genes.tsv", sep="\t", index=False)
    ex = _exclude(a.common_exclude) if a.common_exclude else set()
    for name, files in (("ppm", a.ppm or []), ("copies", a.copies or [])):
        parts = [x for x in (pd.read_parquet(f) for f in ordered(by(files, f".{name}.parquet"))) if not x.empty]
        W = rules.merge_first_wins(parts)[0] if parts else pd.DataFrame()
        _matrix_out(W, f"{a.prefix}.{name}.parquet")
        _matrix_out(absq.common_scale(W, ex)[0] if not W.empty else W, f"{a.prefix}.{name}_common.parquet")
    if a.peptides:
        _matrix_out(rules.merge_first_wins([pd.read_parquet(f) for f in ordered(by(a.peptides, ".peptides.parquet"))])[0], f"{a.prefix}.peptides.parquet")
    print(json.dumps({"searches": len(mats), "samples": int(M.shape[1]), "genes": int(M.shape[0])}))


def cmd_coverage(a):
    from .coverage import by_label, curve, levels, mechanism
    M = pd.read_parquet(a.matrix); sh = read_sheet(a.samplesheet)
    M = M[[c for c in M.columns if c in set(sh.sample_id)]]
    gcol, grp = by_label(sh, M.columns)
    mix = label(sh, "mix", M.columns)
    L = levels(M, grp); L.insert(0, "grouped_by", gcol or "none")
    write_table(L, a.levels)
    mech = mechanism(M, mix) if mix.notna().any() else pd.DataFrame(columns=["mechanism", "cells", "share_of_missing"])
    write_table(mech, a.mechanism)
    C = curve(M, grp, draws=a.draws); write_table(C, a.curve)
    if a.mqc_prefix:
        name = Path(a.mqc_prefix).name.removesuffix(".coverage")      # several searches share one section: their rows need the search name
        with open(f"{a.mqc_prefix}_curve_mqc.yaml", "w") as fh:        # YAML: the only format in which MultiQC keeps N as a number
            fh.write("id: 'spark_detection_curve'\nsection_name: 'Proteins analysable versus number of samples'\n"
                     "description: 'x = number of samples measured (random subsets, median of the draws); y = proteins quantified in at least 70 / 50 / 30 % of them (d70 / d50 / d30), per group and overall.'\n"
                     "plot_type: 'linegraph'\npconfig:\n  id: 'spark_detection_curve_plot'\n  title: 'SPARK: proteins analysable versus number of samples'\n  xlab: 'samples (N)'\n  ylab: 'proteins analysable'\ndata:\n")
            for (g, lv), c in C.groupby(["group", "level"], sort=False):
                fh.write(f"  {json.dumps(f'{name}: {g} {lv}')}:\n" + "".join(f"    {int(n)}: {float(y):g}\n" for n, y in zip(c.N, c.proteins_median)))
        with open(f"{a.mqc_prefix}_levels_mqc.tsv", "w") as fh:
            fh.write("# id: 'spark_detection_levels'\n# section_name: 'Coverage per group'\n# description: 'Proteins analysable at d70 / d50 / d30 and missing shares, per group (plex, run block or mix) and overall.'\n# plot_type: 'table'\n")
            L.assign(group=name + ": " + L.group).drop(columns="grouped_by").to_csv(fh, sep="\t", index=False)
    print(json.dumps({"grouped_by": gcol, "groups": int(len(L)), "missing_share": float(L.loc[L.group == "all", "missing_share"].iloc[0])}))


def cmd_mixfit(a):
    from .mixfit import call
    t, qc = call(pd.read_parquet(a.matrix), read_sheet(a.samplesheet), a.mode, a.pca_k, a.padj, a.min_detected)
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    t.to_csv(a.out, index=False)
    Path(a.qc).write_text(json.dumps(qc, indent=1) + "\n") if a.qc else None
    print(json.dumps(qc))


def main(argv=None):
    p = argparse.ArgumentParser(prog="sparkprot", description="SPARK proteomics stages")
    p.add_argument("--version", action="version", version=version())
    sub = p.add_subparsers(dest="cmd", required=True)

    r = sub.add_parser("read", help="MaxQuant proteinGroups.txt -> search directory")
    r.add_argument("--protein-groups", required=True); r.add_argument("--samplesheet", required=True)
    r.add_argument("--search-id"); r.add_argument("--out", required=True); r.set_defaults(f=cmd_read)

    m = sub.add_parser("matrix", help="search -> gene x sample intensity matrix + gene meta")
    m.add_argument("--search", required=True); m.add_argument("--rule", default=rules.DEFAULT_RULE)
    m.add_argument("--out", required=True); m.add_argument("--meta", required=True)
    m.add_argument("--tsv", help="also write the matrix as TSV(.gz) for R steps"); m.set_defaults(f=cmd_matrix)

    d = sub.add_parser("detection", help="matrix -> detection x of n per (gene, sample)")
    d.add_argument("--matrix", required=True); d.add_argument("--samplesheet", required=True)
    d.add_argument("--out", required=True); d.set_defaults(f=cmd_detection)

    n = sub.add_parser("mnar", help="matrix -> aberrant missing-value flags")
    n.add_argument("--matrix", required=True); n.add_argument("--samplesheet", required=True)
    n.add_argument("--fold", type=float, default=mnar.FOLD); n.add_argument("--out", required=True); n.set_defaults(f=cmd_mnar)

    q = sub.add_parser("absq", help="search -> molar ppm (+ copies per cell with --idmap)")
    q.add_argument("--search", required=True); q.add_argument("--rule", default=rules.DEFAULT_RULE)
    q.add_argument("--ppm", required=True); q.add_argument("--idmap"); q.add_argument("--copies")
    q.add_argument("--histones", help="core-histone gene list (ensembl_gene_id, symbol) instead of --idmap")
    q.add_argument("--common-exclude", help="genes left out of the common-scale reference (ensembl_gene_id); also writes *_common.parquet"); q.set_defaults(f=cmd_absq)

    i = sub.add_parser("idmap", help="download and build the versioned id map")
    i.add_argument("--out", required=True); i.add_argument("--release", type=int, default=115)
    i.add_argument("--assembly", default="GRCh38"); i.add_argument("--cache"); i.set_defaults(f=cmd_idmap)

    c = sub.add_parser("complexes", help="per (sample, gene) outlier results -> complex scores + mitotypes (parquet)")
    c.add_argument("--scores", required=True, help="protrider_summary.csv, or a gene-score TSV")
    c.add_argument("--membership", required=True, help="complex membership: geneID, COMPLEX, N_subunits (e.g. CORUM, same gene key as the scores)")
    c.add_argument("--mito-groups", help="optional mito groups in the same format (e.g. MitoCarta)")
    c.add_argument("--gene-to-pathway", help="optional Gene, Pathway table for mitotyping roll-ups")
    c.add_argument("--annotation", help="optional SAMPLE_ID, CATEGORY, KNOWN_MUTATION table")
    c.add_argument("--controls", default="", help="comma-separated reference samples (default: all samples)")
    c.add_argument("--reference-mode", default="twopass"); c.add_argument("--min-genes", type=int, default=3)
    c.add_argument("--mitotypes", help="also write the per-sample pathway mitotypes as TSV")
    c.add_argument("--out", required=True); c.set_defaults(f=cmd_complexes)

    o = sub.add_parser("ora", help="over-representation of gene sets: per sample from PROTRIDER results, or for a gene list against a universe")
    o.add_argument("--gmt", required=True, help="gene sets (GMT), same gene key as the results")
    o.add_argument("--protrider", help="protrider_summary.csv (per-sample ORA of outliers; universe = genes tested in the sample)")
    o.add_argument("--genes", help="selected genes (whitespace-separated file); with --universe")
    o.add_argument("--universe", help="tested genes (whitespace-separated file)")
    o.add_argument("--no-direction", action="store_true", help="test all outliers together instead of down / up separately")
    o.add_argument("--min-size", type=int, default=5); o.add_argument("--max-size", type=int, default=500)
    o.add_argument("--out", required=True); o.set_defaults(f=cmd_ora)

    k = sub.add_parser("ranks", help="PROTRIDER results -> sample, gene, stat (z) for preranked GSEA")
    k.add_argument("--protrider", required=True); k.add_argument("--out", required=True); k.set_defaults(f=cmd_ranks)

    cc = sub.add_parser("complex-calls", help="calibrated complex calls (cohort leave-one-out scaled-t null) + pathway mitotypes from outlier z (MixFit or PROTRIDER summary)")
    cc.add_argument("--scores", required=True, help="mixfit_summary.csv or protrider_summary.csv")
    cc.add_argument("--membership", required=True, help="geneID, COMPLEX table (same gene key as the scores)")
    cc.add_argument("--samplesheet", help="sample sheet; its plex column drives the plex adjustment")
    cc.add_argument("--gene-to-pathway", help="Gene, Pathway table for mitotypes (e.g. MitoCarta pathways)")
    cc.add_argument("--failed", help="file with QC-failed sample ids (calls withheld)")
    cc.add_argument("--null", default="loso", choices=["loso", "twopass"])
    cc.add_argument("--out", required=True); cc.add_argument("--mitotypes"); cc.add_argument("--qc"); cc.set_defaults(f=cmd_complex_calls)

    qq = sub.add_parser("qc", help="per-sample proteome QC (fail / warn flags, sex from chrY proteins)")
    qq.add_argument("--matrix", required=True); qq.add_argument("--samplesheet", required=True)
    qq.add_argument("--scores", help="caller summary (MixFit or PROTRIDER) for the outlier burden")
    qq.add_argument("--maxquant-summary", help="MaxQuant summary.txt for the identification rate per mix")
    qq.add_argument("--identity", help="sample_id, identity_call table (e.g. RNA-protein matching)")
    qq.add_argument("--out", required=True); qq.add_argument("--failed", required=True); qq.add_argument("--agg", required=True); qq.add_argument("--mqc")
    qq.set_defaults(f=cmd_qc)

    lo = sub.add_parser("limma-outlier", help="limma one-sample-against-the-rest outliers (proteomics paper), PROTRIDER summary columns (CSV)")
    lo.add_argument("--matrix", required=True); lo.add_argument("--samplesheet", required=True)
    lo.add_argument("--covariate", default="mix", help="sample-sheet column used as a factor (default mix = TMT mix); 'none' for no covariate")
    lo.add_argument("--max-missing", type=float, default=0.3); lo.add_argument("--padj", type=float, default=0.1)
    lo.add_argument("--out", required=True); lo.add_argument("--qc"); lo.set_defaults(f=cmd_limma_outlier)

    pe = sub.add_parser("peptides", help="MaxQuant peptides.txt -> gene-unique peptide matrix (GENE:SEQUENCE x samples)")
    pe.add_argument("--peptides", required=True); pe.add_argument("--samplesheet", required=True); pe.add_argument("--search-id")
    pe.add_argument("--out", required=True); pe.set_defaults(f=cmd_peptides)

    pc = sub.add_parser("peptide-calls", help="PROTRIDER on peptides -> mix-centred peptide z, Simes per gene (PROTRIDER summary columns)")
    pc.add_argument("--scores", required=True, help="protrider_summary.csv of the peptide fit"); pc.add_argument("--samplesheet", required=True)
    pc.add_argument("--batch-column", default="mix"); pc.add_argument("--fit-parameters", help="fit_parameters.csv of the peptide fit; needed for a Student-t fit")
    pc.add_argument("--config", help="PROTRIDER config: outlier_threshold, pval_adj and pval_sided apply to the calls")
    pc.add_argument("--padj", type=float, help="overrides the config (default 0.1)"); pc.add_argument("--out", required=True); pc.add_argument("--detail", required=True); pc.add_argument("--qc")
    pc.set_defaults(f=cmd_peptide_calls)

    im = sub.add_parser("impute", help="optional imputation of the matrix before PROTRIDER (none, mindet, qrilc, knn, svd, missforest)")
    im.add_argument("--matrix", required=True); im.add_argument("--method", default="none")
    im.add_argument("--floor", type=float, default=0.3, help="minimum detected share of a gene"); im.add_argument("--threads", type=int, default=4)
    im.add_argument("--out", required=True); im.set_defaults(f=cmd_impute)

    cf = sub.add_parser("call-flags", help="PROTRIDER summary -> batch-centred z, p, padj and calls, with mix-mate and stability flags")
    cf.add_argument("--scores", required=True); cf.add_argument("--samplesheet", required=True)
    cf.add_argument("--no-centring", action="store_true", help="keep the z of the fit (default: centre on the batch median, recompute p, padj, calls)")
    cf.add_argument("--batch-column", default="mix"); cf.add_argument("--padj", type=float, help="overrides the config (default 0.1)")
    cf.add_argument("--config", help="PROTRIDER config: outlier_threshold, pval_adj and pval_sided apply to the recomputed calls")
    cf.add_argument("--measured", help="the gene matrix before imputation: cells without a value there get no z and no call")
    cf.add_argument("--fit-parameters", help="PROTRIDER fit_parameters.csv; needed to centre a Student-t fit")
    cf.add_argument("--out", required=True); cf.add_argument("--qc"); cf.set_defaults(f=cmd_call_flags)

    xq = sub.add_parser("qc-external", help="QC of an external label-free / DIA report (one report = one batch): summary, replicate matching, per-run table")
    xq.add_argument("--report", required=True); xq.add_argument("--format", required=True, choices=["spectronaut", "diann", "maxquant_lfq"])
    xq.add_argument("--runs", help="CSV run, sample: which runs are replicates of one sample"); xq.add_argument("--q-max", type=float, default=0.01)
    xq.add_argument("--out", required=True, help="summary JSON"); xq.add_argument("--runs-out", required=True, help="per-run table (TSV / parquet)")
    xq.set_defaults(f=cmd_qc_external)

    rs = sub.add_parser("run-summary", help="caller summaries of one search -> MultiQC tables of calls per sample and caller")
    rs.add_argument("--files", nargs="+", required=True, help="*.protrider_calls.csv, *.mixfit_summary.csv, *.limma_outlier_summary.csv, *.peptide_gene_summary.csv")
    rs.add_argument("--out", required=True, help="<name>_mqc.tsv"); rs.set_defaults(f=cmd_run_summary)

    bc = sub.add_parser("batch", help="the PROTRIDER input: optional batch correction (bridge_rowshift, pooled_reference), then one reference channel per fit")
    bc.add_argument("--matrix", required=True); bc.add_argument("--samplesheet", required=True)
    bc.add_argument("--mode", required=True); bc.add_argument("--batch-column", default="mix"); bc.add_argument("--references-per-fit", type=int, default=1); bc.add_argument("--out", required=True)
    bc.set_defaults(f=cmd_batch)

    tb = sub.add_parser("tables", help="full and clinical result tables: one row per (sample, gene), unmeasured cells included")
    for o in ("--detection", "--mnar", "--scores", "--samplesheet", "--full", "--clinical"):
        tb.add_argument(o, required=True)
    for o in ("--ppm", "--copies", "--ppm-common", "--copies-common", "--genes", "--qc", "--detectability"):
        tb.add_argument(o)
    tb.add_argument("--fit-id", default="default", help="fit id in the detectability coefficients"); tb.add_argument("--caller", default="PROTRIDER")
    tb.set_defaults(f=cmd_tables)

    mg = sub.add_parser("merge", help="per-search matrices, gene meta, ppm, copies -> one cohort (first search in sheet order wins per sample)")
    mg.add_argument("--matrices", nargs="+", required=True); mg.add_argument("--genes", nargs="+", required=True)
    mg.add_argument("--ppm", nargs="*"); mg.add_argument("--copies", nargs="*"); mg.add_argument("--peptides", nargs="*"); mg.add_argument("--common-exclude")
    mg.add_argument("--samplesheet", required=True); mg.add_argument("--prefix", required=True); mg.set_defaults(f=cmd_merge)

    cv = sub.add_parser("coverage", help="coverage per plex / run block (d70 / d50 / d30), missing-value mechanism, proteins analysable versus N")
    cv.add_argument("--matrix", required=True); cv.add_argument("--samplesheet", required=True); cv.add_argument("--draws", type=int, default=20)
    cv.add_argument("--levels", required=True); cv.add_argument("--mechanism", required=True); cv.add_argument("--curve", required=True)
    cv.add_argument("--mqc-prefix"); cv.set_defaults(f=cmd_coverage)

    x = sub.add_parser("mixfit", help="matrix + sample sheet (mix, is_bridge) -> MixFit outlier calls in PROTRIDER summary columns (CSV)")
    x.add_argument("--matrix", required=True); x.add_argument("--samplesheet", required=True)
    x.add_argument("--mode", default="blup_loo", help="mix-effect estimate: blup_loo (default), blup, members_loo, members, bridge, none")
    x.add_argument("--pca-k", type=int, default=100, help="cross-fitted PCA components removed (0 = off)")
    x.add_argument("--padj", type=float, default=0.1, help="outlier cutoff on BH-adjusted p within each sample")
    x.add_argument("--min-detected", type=float, default=0.7, help="minimum detected share of the scored samples per gene")
    x.add_argument("--out", required=True); x.add_argument("--qc"); x.set_defaults(f=cmd_mixfit)

    a = p.parse_args(argv)
    a.f(a)


if __name__ == "__main__":
    main()
