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
        return "0.1.0.dev0"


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
    _matrix_out(rules.gene_matrix(s, a.rule), a.out)
    write_table(rules.gene_meta(s, a.rule), a.meta)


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


def main(argv=None):
    p = argparse.ArgumentParser(prog="sparkprot", description="SPARK proteomics stages")
    p.add_argument("--version", action="version", version=version())
    sub = p.add_subparsers(dest="cmd", required=True)

    r = sub.add_parser("read", help="MaxQuant proteinGroups.txt -> search directory")
    r.add_argument("--protein-groups", required=True); r.add_argument("--samplesheet", required=True)
    r.add_argument("--search-id"); r.add_argument("--out", required=True); r.set_defaults(f=cmd_read)

    m = sub.add_parser("matrix", help="search -> gene x sample intensity matrix + gene meta")
    m.add_argument("--search", required=True); m.add_argument("--rule", default=rules.DEFAULT_RULE)
    m.add_argument("--out", required=True); m.add_argument("--meta", required=True); m.set_defaults(f=cmd_matrix)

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

    a = p.parse_args(argv)
    a.f(a)


if __name__ == "__main__":
    main()
