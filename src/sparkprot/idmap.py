"""Versioned id map: Ensembl gene / transcript / protein <-> UniProt accession + isoform <-> HGNC id, symbol, aliases; chromosome and biotype.

Built from public files only (DESIGN.md 3.1); every build writes a manifest with source URLs, sizes and sha256:
  Ensembl  <release>/tsv/homo_sapiens/Homo_sapiens.<assembly>.<release>.uniprot.tsv.gz   ENSG/ENST/ENSP <-> UniProt (SwissProt, TrEMBL, isoforms)
           <release>/gtf/homo_sapiens/Homo_sapiens.<assembly>.<release>.chr.gtf.gz       gene name, biotype, chromosome (gene lines only)
  HGNC     hgnc_complete_set.txt                                                          hgnc_id, approved / alias / previous symbols, Ensembl gene
Outputs (prefix idmap_<assembly>_e<release>_hgnc<date>):
  .proteins.parquet  one row per (ENSP, UniProt accession): ensembl_gene_id, ensembl_transcript_id, ensembl_protein_id, uniprot_acc,
                     uniprot_isoform (accession-n, or empty), uniprot_db (swissprot / trembl)
  .genes.parquet     one row per ENSG: gene_name, biotype, chrom, start, end, hgnc_id, hgnc_symbol
  .symbols.parquet   symbol -> hgnc_id, kind (approved / alias / previous)   (symbols are never used as keys, only to resolve user input)
  .manifest.json
Replaces cowrd's FASTA-header-only keying (build_protein_matrices.py) and the gene_key / HGNC harmonisation (GENE-ID-HARMONIZATION, 2026-11-07).
"""
from __future__ import annotations

import datetime as dt
import gzip
import hashlib
import json
import urllib.request
from pathlib import Path

import pandas as pd

ENSEMBL = "https://ftp.ensembl.org/pub/release-{rel}"
HGNC = "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt"


def sources(release: int = 115, assembly: str = "GRCh38") -> dict:
    base = ENSEMBL.format(rel=release)
    return {"uniprot": f"{base}/tsv/homo_sapiens/Homo_sapiens.{assembly}.{release}.uniprot.tsv.gz",
            "gtf": f"{base}/gtf/homo_sapiens/Homo_sapiens.{assembly}.{release}.chr.gtf.gz",
            "hgnc": HGNC}


def _fetch(url: str, dest: Path) -> dict:
    if not dest.exists():
        tmp = dest.with_suffix(dest.suffix + ".part")
        with urllib.request.urlopen(url, timeout=600) as r, open(tmp, "wb") as f:
            while chunk := r.read(1 << 20):
                f.write(chunk)
        tmp.rename(dest)
    h = hashlib.sha256(dest.read_bytes()).hexdigest()
    return {"url": url, "file": dest.name, "bytes": dest.stat().st_size, "sha256": h}


def read_uniprot_xref(path) -> pd.DataFrame:
    x = pd.read_csv(path, sep="\t", dtype=str, usecols=["gene_stable_id", "transcript_stable_id", "protein_stable_id", "xref", "db_name"])
    x = x.rename(columns={"gene_stable_id": "ensembl_gene_id", "transcript_stable_id": "ensembl_transcript_id",
                          "protein_stable_id": "ensembl_protein_id", "xref": "uniprot"})
    iso = x.db_name == "Uniprot_isoform"
    x["uniprot_acc"] = x.uniprot.str.split("-").str[0]
    x["uniprot_isoform"] = x.uniprot.where(iso, "")
    db = x.db_name.map({"Uniprot/SWISSPROT": "swissprot", "Uniprot/SPTREMBL": "trembl"})
    # isoform rows carry no db; they belong to a SwissProt entry
    x["uniprot_db"] = db.fillna("swissprot")
    x = x.drop(columns=["uniprot", "db_name"])
    # one row per (ENSP, accession): keep the isoform where Ensembl gives one
    x = x.sort_values("uniprot_isoform", ascending=False).drop_duplicates(["ensembl_protein_id", "uniprot_acc"])
    return x.sort_values(["ensembl_gene_id", "ensembl_protein_id", "uniprot_acc"]).reset_index(drop=True)


def read_gtf_genes(path) -> pd.DataFrame:
    rows = []
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.split("\t", 9)
            if len(p) < 9 or p[2] != "gene":
                continue
            a = dict(kv.strip().split(" ", 1) for kv in p[8].strip().rstrip(";").split(";") if kv.strip())
            rows.append((a["gene_id"].strip('"'), a.get("gene_version", "").strip('"'), a.get("gene_name", "").strip('"'),
                         a.get("gene_biotype", "").strip('"'), p[0], int(p[3]), int(p[4])))
    return pd.DataFrame(rows, columns=["ensembl_gene_id", "gene_version", "gene_name", "biotype", "chrom", "start", "end"])


def read_hgnc(path) -> tuple[pd.DataFrame, pd.DataFrame]:
    h = pd.read_csv(path, sep="\t", dtype=str, usecols=["hgnc_id", "symbol", "status", "alias_symbol", "prev_symbol", "ensembl_gene_id"])
    h = h[h.status == "Approved"]
    sym = [h[["symbol", "hgnc_id"]].assign(kind="approved")]
    for col, kind in (("alias_symbol", "alias"), ("prev_symbol", "previous")):
        s = h[["hgnc_id", col]].dropna()
        s = s.assign(symbol=s[col].str.split("|")).explode("symbol")[["symbol", "hgnc_id"]]
        sym.append(s.assign(kind=kind))
    symbols = pd.concat(sym, ignore_index=True).drop_duplicates()
    genes = h.dropna(subset=["ensembl_gene_id"])[["ensembl_gene_id", "hgnc_id", "symbol"]].rename(columns={"symbol": "hgnc_symbol"})
    # a few ENSG carry two HGNC ids (e.g. a lncRNA split into two HGNC entries): one row per ENSG, ids joined by ";"
    genes = genes.sort_values("hgnc_id").groupby("ensembl_gene_id", as_index=False).agg(";".join)
    return genes, symbols


def assemble(uniprot_path, gtf_path, hgnc_path) -> dict:
    proteins = read_uniprot_xref(uniprot_path)
    hg, symbols = read_hgnc(hgnc_path)
    genes = read_gtf_genes(gtf_path).merge(hg, on="ensembl_gene_id", how="left")
    return {"proteins": proteins, "genes": genes, "symbols": symbols}


def build(out_dir, release: int = 115, assembly: str = "GRCh38", cache=None) -> Path:
    """Download (cached), assemble and write the versioned map; returns the path prefix."""
    out = Path(out_dir); out.mkdir(parents=True, exist_ok=True)
    cache = Path(cache or out / "sources"); cache.mkdir(parents=True, exist_ok=True)
    src = sources(release, assembly)
    man = {k: _fetch(u, cache / Path(u).name) for k, u in src.items()}
    t = assemble(*(cache / man[k]["file"] for k in ("uniprot", "gtf", "hgnc")))
    stamp = dt.date.today().strftime("%Y%m%d")
    prefix = out / f"idmap_{assembly}_e{release}_hgnc{stamp}"
    for k, df in t.items():
        df.to_parquet(f"{prefix}.{k}.parquet", index=False)
    man.update({"assembly": assembly, "ensembl_release": release, "built": stamp, "rows": {k: int(len(v)) for k, v in t.items()}})
    Path(f"{prefix}.manifest.json").write_text(json.dumps(man, indent=1) + "\n")
    return prefix


def load(prefix) -> dict:
    return {k: pd.read_parquet(f"{prefix}.{k}.parquet") for k in ("proteins", "genes", "symbols")}
