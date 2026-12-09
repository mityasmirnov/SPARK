import numpy as np

from sparkprot.io_maxquant import read_protein_groups
from sparkprot.rules import gene_matrix, gene_meta, merge_first_wins
from sparkprot.schema import validate_samples
from synth import sample_sheet, write_protein_groups

G1, G2, G3, G4 = (f"ENSG{g:011d}" for g in (1, 2, 3, 4))


def _search(tmp_path):
    f = write_protein_groups(tmp_path / "proteinGroups.txt")
    return read_protein_groups(f, validate_samples(sample_sheet()), "a")


def test_reader(tmp_path):
    s = _search(tmp_path)
    assert list(s.X.columns) == ["s1", "s2", "s3"]
    assert np.isnan(s.X.loc["0", "s3"])  # 0 -> missing
    assert s.groups.is_contaminant.sum() == 1 and s.groups.is_reverse.sum() == 1
    assert s.ms1 is not None and list(s.ms1.columns) == ["A"]


def test_lead_gene_min2(tmp_path):
    M = gene_matrix(_search(tmp_path))
    assert list(M.index) == [G1]  # 1-peptide, only-by-site, contaminant and reverse groups gone; paralog G2 not a lead
    assert M.loc[G1].tolist() == [101, 202, 3]  # two groups of gene 1 summed; s3 detected only in the second group


def test_other_rules(tmp_path):
    s = _search(tmp_path)
    leg = gene_matrix(s, "legacy_all_genes")
    assert {G1, G2, G3, G4} <= set(leg.index) and leg.loc[G2, "s1"] == 100  # paralog gets the full group intensity
    spl = gene_matrix(s, "split_by_unique_peptides")
    assert spl.loc[G1, "s1"] == 101 and spl.loc[G2].isna().all()  # paralog has 0 unique peptides -> weight 0 -> not quantified
    assert gene_meta(s).loc[G1, "isoform_ambiguous"]


def test_first_search_wins(tmp_path):
    M = gene_matrix(_search(tmp_path))
    M2 = M * 10
    M2["s4"] = 1.0
    out, src = merge_first_wins([M, M2])
    assert out.loc[G1, "s1"] == 101 and out.loc[G1, "s4"] == 1.0 and src["s4"] == 1


def test_levels(tmp_path):
    from sparkprot.rules import level_matrix
    s = _search(tmp_path)
    g, _ = level_matrix(s, "gene")
    assert g.loc[G1].tolist() == gene_matrix(s).loc[G1].tolist()  # gene level = the default rule
    t, tmap = level_matrix(s, "transcript")
    assert len(t) == 2 and set(tmap.gene) == {G1}  # gene 1 has two groups with different lead transcripts
    v, _ = level_matrix(s, "gene_versioned")
    assert list(v.index) == [G1 + ".1"]
