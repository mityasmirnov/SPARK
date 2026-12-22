"""Defects found in the review of 2026-12-22 (input): each test fails on the code before the fix."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from sparkprot import io_external as ie
from sparkprot.cli import main

D = Path(__file__).parent / "data"
PEP = D / "peptides_synth"


def tmt(tmp_path, header="ENSP{0:011d}.1|ENST{0:011d}.1|ENSG{0:011d}.1|x|y|SYM{0}|100", ibaq=True, label=" run1", n=40):
    """A small proteinGroups.txt with four reporter channels."""
    rng = np.random.default_rng(0); ids = [header.format(i + 1) for i in range(n)]
    t = pd.DataFrame({"Protein IDs": ids, "Majority protein IDs": ids, "Razor + unique peptides": 5, "Peptides": 5, "Mol. weight [kDa]": 50.0, "Potential contaminant": "",
                      "Reverse": "", "Only identified by site": "", "id": range(n)})
    if ibaq:
        t["iBAQ peptides"] = 10
    for k in range(1, 5):
        t[f"Reporter intensity corrected {k}{label}"] = 2.0 ** rng.normal(20, 1, n)
    t.to_csv(tmp_path / "proteinGroups.txt", sep="\t", index=False); return tmp_path / "proteinGroups.txt"


def sheet(tmp_path, text):
    (tmp_path / "s.csv").write_text(text); return str(tmp_path / "s.csv")


def rows(label="run1", n=4):
    return "sample_id,search_id,run_label,channel\n" + "".join(f"S{k},a,{label},{k}\n" for k in range(1, n + 1))


def read(tmp_path, f, s, search="a"):
    main(["read", "--protein-groups", str(f), "--samplesheet", s, "--search-id", search, "--out", str(tmp_path / "x.search")])


def matrix(tmp_path):
    main(["matrix", "--search", str(tmp_path / "x.search"), "--out", str(tmp_path / "m.parquet"), "--meta", str(tmp_path / "g.tsv")]); return pd.read_parquet(tmp_path / "m.parquet")


def test_samples_that_are_not_in_the_file_stop_the_run(tmp_path):
    f = tmt(tmp_path)
    with pytest.raises(ValueError, match=r"S3.*runX"):                                   # a typo in one experiment name removed the sample without a word
        read(tmp_path, f, sheet(tmp_path, rows().replace("S3,a,run1", "S3,a,runX")))
    with pytest.raises(ValueError, match="S2"):                                          # two samples on one channel: the first one was lost
        read(tmp_path, f, sheet(tmp_path, rows().replace("S3,a,run1,3", "S3,a,run1,2")))
    with pytest.raises(ValueError, match="T9"):
        main(["peptides", "--peptides", str(PEP / "peptides.txt.gz"), "--samplesheet", sheet(tmp_path, "sample_id,run_label,channel\nS00,m1,1\nT9,m1,77\n"),
              "--out", str(tmp_path / "p.parquet")])


def test_search_with_one_unnamed_experiment(tmp_path):
    read(tmp_path, tmt(tmp_path, label=""), sheet(tmp_path, rows(label="")))
    assert matrix(tmp_path).shape == (40, 4)


def test_blank_after_a_flag_or_search_id(tmp_path):
    read(tmp_path, tmt(tmp_path), sheet(tmp_path, "sample_id,search_id,run_label,channel,exclude\nS1,a ,run1,1,\nS2,a,run1,2,true \nS3,a,run1,3,\n"))
    assert list(matrix(tmp_path).columns) == ["S1", "S3"]


def test_tmt_search_without_ibaq_still_gives_copies(tmp_path):
    f = tmt(tmp_path, ibaq=False); h = pd.read_csv(Path(__file__).parents[1] / "assets" / "core_histone_genes.tsv", sep="\t", comment="#")
    t = pd.read_csv(f, sep="\t"); g = h.ensembl_gene_id[0]
    t.loc[0, ["Protein IDs", "Majority protein IDs"]] = f"ENSP00000000999.1|ENST00000000999.1|{g}.1|x|y|H|100"; t.to_csv(f, sep="\t", index=False)
    read(tmp_path, f, sheet(tmp_path, rows()))
    main(["absq", "--search", str(tmp_path / "x.search"), "--ppm", str(tmp_path / "ppm.parquet"), "--copies", str(tmp_path / "copies.parquet"),
          "--histones", str(Path(__file__).parents[1] / "assets" / "core_histone_genes.tsv"), "--common-exclude", str(Path(__file__).parents[1] / "assets" / "common_scale_exclude.tsv")])
    assert pd.read_parquet(tmp_path / "ppm.parquet").empty and pd.read_parquet(tmp_path / "ppm_common.parquet").empty
    assert pd.read_parquet(tmp_path / "copies.parquet").shape[1] == 4


def test_uniprot_fasta_gives_a_clear_message(tmp_path):
    read(tmp_path, tmt(tmp_path, header="sp|P{0:05d}|AAA{0}_HUMAN"), sheet(tmp_path, rows()))
    with pytest.raises(ValueError, match="GENCODE"):
        matrix(tmp_path)


def lfq(tmp_path, **kw):
    t = pd.DataFrame({"id": [0, 1, 2], "Protein IDs": ["P1", "P2", "P3"], "LFQ intensity r1": [1.0, 2, 3], "LFQ intensity r2": [2.0, 3, 0], **kw})
    t.to_csv(tmp_path / "lfq.txt", sep="\t", index=False); return tmp_path / "lfq.txt"


def test_lfq_symbols_from_the_fasta_headers(tmp_path):
    s = ie.read_maxquant_lfq(lfq(tmp_path, **{"Fasta headers": ["sp|P1|A_HUMAN Alpha OS=Homo sapiens OX=9606 GN=ABC1 PE=1 SV=2", "sp|P2|B_HUMAN Beta GN=DEF2 PE=1", ""]}))
    assert list(ie.gene_matrix_by_symbol(s).index) == ["ABC1", "DEF2"]
    with pytest.raises(ValueError, match="gene symbol"):
        ie.gene_matrix_by_symbol(ie.read_maxquant_lfq(lfq(tmp_path)))


def test_contaminant_tags_of_dia_fastas(tmp_path):
    pd.DataFrame({"Protein.Group": ["P02768", "cRAP-P02769", "Cont_P02768", "Q1"], "Genes": ["ALB", "ALB", "ALB", "CONTA"], "a.raw": [1.0, 2, 3, 4]}).to_csv(tmp_path / "d.tsv", sep="\t", index=False)
    s, n = ie.filter_groups(ie.read_diann_pg_matrix(tmp_path / "d.tsv"))
    assert n["contaminant"] == 2 and ie.gene_matrix_by_symbol(s).loc["ALB"].item() == 1.0


def test_gzipped_tab_separated_spectronaut(tmp_path):
    pd.DataFrame({"PG.ProteinGroups": ["P1", "P2"], "PG.Genes": ["A", "B"], "[1] x.raw.PG.Quantity": [1.0, np.nan]}).to_csv(tmp_path / "r.tsv.gz", sep="\t", index=False)
    assert list(ie.read_spectronaut_wide(tmp_path / "r.tsv.gz").X.columns) == ["x"]


def test_merged_gene_meta_has_one_value_per_gene_in_matrix_order(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path); m = D / "merge_synth"
    for k, amb, n in (("sA", "False", "1"), ("sB", "True", "2")):
        g = pd.read_csv(m / f"{k}.genes.tsv", sep="\t", dtype=str).assign(isoform_ambiguous=amb, n_groups=n); g.to_csv(tmp_path / f"{k}.genes.tsv", sep="\t", index=False)
    main(["merge", "--matrices", str(m / "sA.matrix.parquet"), str(m / "sB.matrix.parquet"), "--genes", "sA.genes.tsv", "sB.genes.tsv", "--samplesheet", str(m / "samplesheet.csv"), "--prefix", "c"])
    G = pd.read_csv("c.genes.tsv", sep="\t", dtype=str).set_index("gene"); M = pd.read_parquet("c.matrix.parquet")
    assert list(G.index) == list(M.index) and set(G.isoform_ambiguous) <= {"True", "False"} and set(G.n_groups) <= {"1", "2"}
    both = set(pd.read_parquet(m / "sA.matrix.parquet").index) & set(pd.read_parquet(m / "sB.matrix.parquet").index)
    assert (G.loc[list(both), "isoform_ambiguous"] == "True").all() and (G.loc[list(both), "n_groups"] == "2").all()


def test_sheet_schema_follows_the_docs():
    root = Path(__file__).parents[1]
    assert "run_label" not in json.loads((root / "assets/schema_input.json").read_text())["items"]["required"]
    p = json.loads((root / "nextflow_schema.json").read_text()); p = next(v["properties"]["input"] for v in p["$defs"].values() if "input" in v.get("properties", {}))
    import re
    assert re.match(p["pattern"], "sheet.tsv") and re.match(p["pattern"], "sheet.csv") and "mimetype" not in p
