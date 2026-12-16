"""sparkprot command line: one subcommand per pipeline stage (each Nextflow module calls one).

A search is stored as a directory: groups.parquet, X.parquet (groups x samples), ms1.parquet (optional), meta.json.
Matrices (genes x samples) are Parquet with the row index kept.
"""
from __future__ import annotations

import argparse
import json
from importlib.metadata import version as _pkg_version
from pathlib import Path

import pandas as pd

from . import absq, detection, idmap, mnar, rules
from .io_maxquant import read_protein_groups
from .schema import Search, validate_samples, write_table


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


def cmd_read(a):
    s = read_protein_groups(a.protein_groups, read_sheet(a.samplesheet), a.search_id)
    save_search(s, a.out)


def cmd_matrix(a):
    s = load_search(a.search)
    M = rules.gene_matrix(s, a.rule)
    _matrix_out(M, a.out)
    write_table(rules.gene_meta(s, a.rule), a.meta)
    if a.tsv:  # plain-text copy for R steps (limma): genes x samples, linear intensity, empty = missing
        M.rename_axis("gene").to_csv(a.tsv, sep="\t", na_rep="")


def cmd_detection(a):
    write_table(detection.cell_table(pd.read_parquet(a.matrix), read_sheet(a.samplesheet)), a.out)


def cmd_mnar(a):
    write_table(mnar.classify(pd.read_parquet(a.matrix), read_sheet(a.samplesheet), fold=a.fold), a.out)


def cmd_absq(a):
    s = load_search(a.search)
    _matrix_out(absq.molar_ppm(s, a.rule), a.ppm)
    if a.idmap and a.copies:
        g = idmap.load(a.idmap)["genes"]
        sym = dict(zip(g.ensembl_gene_id, g.hgnc_symbol.fillna(g.gene_name)))
        H = absq.histone_signal(s, sym.get)
        _matrix_out(absq.copies_per_cell(rules.gene_matrix(s, a.rule), H, absq.gene_mw_kda(s, a.rule)), a.copies)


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
    if rows and "sampleID" in rows[0]:  # PROTRIDER summary -> the library's column names
        rows = [{**r, "SAMPLE_ID": r["sampleID"], "geneID": r["proteinID"]} for r in rows]
    samples = sorted({r["SAMPLE_ID"] for r in rows})
    annot = _table_rows(a.annotation) if a.annotation else [{"SAMPLE_ID": s, "CATEGORY": "", "KNOWN_MUTATION": ""} for s in samples]
    controls = [c for c in a.controls.split(",") if c] if a.controls else samples  # default: the whole cohort is the reference
    res = run_full_complexes_pipeline(long_rows=rows, corum=_table_rows(a.membership), mito_groups=_table_rows(a.mito_groups) if a.mito_groups else None,
                                      gene_to_pathway=_table_rows(a.gene_to_pathway) if a.gene_to_pathway else [], annot=annot, control_samples=controls,
                                      reference_mode=a.reference_mode, min_genes=a.min_genes)
    write_evidence_complex_parquet(res["evidence"], a.out, members=res["members"])
    print(json.dumps({"evidence_rows": len(res["evidence"]), "complex_rows": len(res["complex"]), "mitotype_rows": len(res["mitotype"]), "member_rows": len(res["members"])}))


def _summary(path):
    return pd.read_csv(path, sep="," if str(path).endswith(".csv") else "\t", low_memory=False)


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
    q.add_argument("--ppm", required=True); q.add_argument("--idmap"); q.add_argument("--copies"); q.set_defaults(f=cmd_absq)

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

    x = sub.add_parser("mixfit", help="matrix + sample sheet (mix, is_bridge) -> MixFit outlier calls in PROTRIDER summary columns (CSV)")
    x.add_argument("--matrix", required=True); x.add_argument("--samplesheet", required=True)
    x.add_argument("--mode", default="blup_loo", help="mix-effect estimate: blup_loo (default), blup, members_loo, members, bridge, none")
    x.add_argument("--pca-k", type=int, default=100, help="cross-fitted PCA components removed (0 = off)")
    x.add_argument("--padj", type=float, default=0.1, help="outlier cutoff on BH-adjusted p within each sample")
    x.add_argument("--min-detected", type=float, default=0.3, help="minimum detected share of the scored samples per gene")
    x.add_argument("--out", required=True); x.add_argument("--qc"); x.set_defaults(f=cmd_mixfit)

    a = p.parse_args(argv)
    a.f(a)


if __name__ == "__main__":
    main()
