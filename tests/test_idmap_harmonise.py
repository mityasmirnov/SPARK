import gzip

import pandas as pd

from sparkprot import idmap
from sparkprot.harmonise import annotate
from synth import hdr


def _sources(tmp):
    up = tmp / "u.tsv"
    up.write_text("gene_stable_id\ttranscript_stable_id\tprotein_stable_id\txref\tdb_name\tinfo_type\n"
                  "ENSG00000000001\tENST00000000001\tENSP00000000001\tP11111\tUniprot/SWISSPROT\tDIRECT\n"
                  "ENSG00000000001\tENST00000000001\tENSP00000000001\tP11111-2\tUniprot_isoform\tDIRECT\n"
                  "ENSG00000000002\tENST00000000002\tENSP00000000002\tQ22222\tUniprot/SPTREMBL\tDIRECT\n")
    gtf = tmp / "g.gtf.gz"
    with gzip.open(gtf, "wt") as f:
        f.write("#!genome-build test\n")
        f.write('1\tens\tgene\t10\t20\t.\t+\t.\tgene_id "ENSG00000000001"; gene_version "3"; gene_name "AAA1"; gene_biotype "protein_coding";\n')
        f.write('Y\tens\tgene\t30\t40\t.\t+\t.\tgene_id "ENSG00000000002"; gene_version "1"; gene_name "BBB2"; gene_biotype "protein_coding";\n')
        f.write('1\tens\ttranscript\t10\t20\t.\t+\t.\tgene_id "ENSG00000000001";\n')
    hg = tmp / "h.txt"
    hg.write_text("hgnc_id\tsymbol\tstatus\talias_symbol\tprev_symbol\tensembl_gene_id\n"
                  "HGNC:1\tAAA1\tApproved\tA1|OLD1\t\tENSG00000000001\n"
                  "HGNC:2\tBBB2\tApproved\t\tBB\tENSG00000000002\n")
    return up, gtf, hg


def test_assemble(tmp_path):
    t = idmap.assemble(*_sources(tmp_path))
    p = t["proteins"].set_index("uniprot_acc")
    assert p.loc["P11111", "uniprot_isoform"] == "P11111-2" and p.loc["Q22222", "uniprot_db"] == "trembl"
    g = t["genes"].set_index("ensembl_gene_id")
    assert g.loc["ENSG00000000002", "chrom"] == "Y" and g.loc["ENSG00000000001", "hgnc_id"] == "HGNC:1" and len(g) == 2
    s = t["symbols"]
    assert set(s[s.hgnc_id == "HGNC:1"].kind) == {"approved", "alias"} and "BB" in set(s.symbol)


def test_harmonise_both_header_styles(tmp_path):
    maps = idmap.assemble(*_sources(tmp_path))
    groups = pd.DataFrame({"group_id": ["0", "1", "2"],
                           "protein_ids": [f"{hdr(1, 1)};{hdr(2, 2)}", "sp|P11111-2|AAA1_HUMAN;CON__P00761", "REV__X"]})
    a = annotate(groups, maps).set_index("group_id")
    assert a.loc["0", "isoform_ambiguous"] and a.loc["0", "symbols"] == "AAA1;BBB2" and a.loc["0", "uniprot_ids"] == "P11111;Q22222"
    assert a.loc["1", "lead_gene"] == "ENSG00000000001" and a.loc["1", "lead_uniprot"] == "P11111-2" and not a.loc["1", "isoform_ambiguous"]
    assert pd.isna(a.loc["2", "lead_gene"])


def test_ids_detect_and_cross_match(tmp_path):
    from sparkprot.ids import detect, to_gene
    maps = idmap.assemble(*_sources(tmp_path))
    assert detect(["P11111", "Q22222-1", "CON__X"])[0] == "uniprot"
    assert detect(["ENSG00000000001.3", "ENSG00000000002"])[0] == "ensembl_gene"
    assert detect(["HGNC:1"])[0] == "hgnc_id" and detect(["AAA1", "BBB2"])[0] == "symbol"
    cases = {"ensembl_gene": ["ENSG00000000001.3"], "ensembl_transcript": ["ENST00000000002.7"], "ensembl_protein": ["ENSP00000000001"],
             "uniprot": ["P11111-2"], "hgnc_id": ["HGNC:2"], "symbol": ["OLD1"]}
    want = {"ensembl_gene": "ENSG00000000001", "ensembl_transcript": "ENSG00000000002", "ensembl_protein": "ENSG00000000001",
            "uniprot": "ENSG00000000001", "hgnc_id": "ENSG00000000002", "symbol": "ENSG00000000001"}
    for k, v in cases.items():
        assert to_gene(v, maps).ensembl_gene_id[0] == want[k], k
    r = to_gene(["Q22222;P11111", "Z9ZZZ9"], maps, "uniprot")
    assert r.ensembl_gene_id[0] == "ENSG00000000002" and r.genes[0].count(";") == 1 and r.mapped_via[1] == "unmapped"
    assert to_gene(["BBB2"], maps).symbol[0] == "BBB2"
