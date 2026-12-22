"""Defects found in the review of 2026-12-22 (QC, missing values, coverage, tables, complexes): each test fails on the code before the fix."""
import numpy as np
import pandas as pd

from sparkprot import qc
from sparkprot.complex_calls import call_complexes
from sparkprot.complexes.mitotyping import pathway_parent_l1
from sparkprot.coverage import by_label
from sparkprot.detection import cell_table
from sparkprot.mnar import classify
from sparkprot.tables import clinical_table, full_table


def matrix(n_genes=60, n=12, seed=0):
    rng = np.random.default_rng(seed)
    M = pd.DataFrame(2 ** rng.normal(20, 1, (n_genes, n)), index=[f"G{i:02d}" for i in range(n_genes)], columns=[f"S{j:02d}" for j in range(n)])
    if n_genes > 5:
        M.iloc[5, 3] = np.nan
    return M


def test_a_sheet_without_mix_runs_through_missing_values_qc_and_tables():
    M = matrix(); sheet = pd.DataFrame({"sample_id": M.columns})
    for s in (sheet, sheet.assign(mix=np.nan)):
        m = classify(M, s)
        assert m[(m.gene == "G05") & (m.sample_id == "S03")].mnar_class.item() == "few_mates"     # no mix: nothing to compare with, not a flag
        t, _ = qc.run(M, s)
        assert len(t) == 12 and t.corr_mix.notna().all()
        c = clinical_table(full_table(cell_table(M, s), m, pd.DataFrame({"sampleID": ["S00"], "proteinID": ["G00"], "PROTEIN_ZSCORE": [1.0], "PROTEIN_LOG2FC": [0.1],
                                                                        "PROTEIN_PVALUE": [0.3], "PROTEIN_PADJ": [1.0]}), s))
        assert len(c) == M.size and c.detected_in_mix.eq("").all()


def test_samples_without_a_family_or_mix_are_not_one_group():
    M = matrix(); sheet = pd.DataFrame({"sample_id": M.columns, "mix": "m1", "family": [np.nan] * 12})
    m = classify(M, sheet)
    assert m[(m.gene == "G05") & (m.sample_id == "S03")].mnar_class.item() == "missing_value"      # eleven mix-mates, none of them family
    half = sheet.assign(mix=["m1"] * 6 + [np.nan] * 6)
    d = cell_table(M, half).set_index("sample_id")
    assert d.loc["S00", "n_samples_mix"].eq(6).all() and d.loc["S08", "n_samples_mix"].isna().all()


def test_coverage_groups_come_from_the_samples_of_the_search():
    sheet = pd.DataFrame({"sample_id": ["A", "B", "C", "D"], "plex": ["10", "10", None, None], "mix": ["m1", "m1", "m2", None]})
    assert by_label(sheet, ["A", "B"])[0] == "plex"
    col, lab = by_label(sheet, ["C", "D"])                    # the second search has no plex: its own mix column is used
    assert col == "mix" and lab.isna().tolist() == [False, True]
    assert by_label(sheet, ["D"]) == (None, None)


def test_merged_gene_meta_keeps_the_low_quality_flag():
    M = matrix(3, 4); s = pd.DataFrame({"sample_id": M.columns, "mix": "m1"})
    summ = pd.DataFrame({"sampleID": ["S00"], "proteinID": ["G00"], "PROTEIN_ZSCORE": [1.0], "PROTEIN_LOG2FC": [0.1], "PROTEIN_PVALUE": [0.3], "PROTEIN_PADJ": [1.0]})
    meta = pd.DataFrame({"gene": ["G00", "G01", "G02"], "isoform_ambiguous": ["False;True", "False;False", "False"], "n_groups": ["1;1", "1;2", "1"]})
    t = full_table(cell_table(M, s), classify(M, s), summ, s, gene_meta=meta).drop_duplicates("gene").set_index("gene")
    assert t.protein_qc_low.tolist() == [True, True, False]


def test_detectability_only_where_the_fit_tested_the_protein():
    M = matrix(3, 4); s = pd.DataFrame({"sample_id": M.columns, "mix": "m1"})
    summ = pd.DataFrame({"sampleID": ["S00"], "proteinID": ["G00"], "PROTEIN_ZSCORE": [1.0], "PROTEIN_LOG2FC": [0.1], "PROTEIN_PVALUE": [0.3], "PROTEIN_PADJ": [1.0]})
    t = full_table(cell_table(M, s), classify(M, s), summ, s, detect=pd.DataFrame({"ensembl_gene_id": ["G00", "G01"], "detect_p50": [0.9, 0.8], "detect_p75": [1.0, 1.0]}))
    assert t.detect_p50.notna().sum() == 1 and t[t.z.notna()].detect_p50.item() == 0.9


def y_cohort(sex, male_level, n_mix=6, per_mix=10, seed=0):
    """TMT-like: chrY proteins at a high level in males, at background in females."""
    rng = np.random.default_rng(seed); n = n_mix * per_mix
    X = pd.DataFrame(2 ** rng.normal(20, 0.3, (200, n)), columns=[f"S{i:03d}" for i in range(n)], index=[f"ENSG{i:011d}" for i in range(200)])
    for g in ("ENSG00000129824", "ENSG00000067048", "ENSG00000198692"):
        X.loc[g] = 2 ** np.where(np.asarray(sex) == "male", rng.normal(20, 0.2, n), rng.normal(20 - male_level, 0.7, n))
    return X, pd.DataFrame({"sample_id": X.columns, "mix": np.repeat([f"m{k}" for k in range(n_mix)], per_mix), "sex": sex})


def test_females_are_not_called_male_when_a_cohort_has_few_males():
    X, s = y_cohort(["female"] * 60, 4)
    t, _ = qc.run(X, s)
    assert t.sex_expr.isna().all() and not t.flag_sex.eq(1).any()       # no recorded male anywhere: no male level, not assessed
    X, s = y_cohort((["male"] * 3 + ["female"] * 7) * 6, 4)
    t, _ = qc.run(X, s)
    assert (t.sex_expr == t.sex_recorded).mean() > 0.95 and not t.flag_sex.eq(1).any()


def test_label_free_females_have_no_chry_protein():
    sex = (["male"] * 5 + ["female"] * 5) * 2
    X, s = y_cohort(sex, 4, n_mix=2)
    X.loc[["ENSG00000129824", "ENSG00000067048", "ENSG00000198692"], [c for c, x in zip(X, sex) if x == "female"]] = np.nan
    s.loc[9, "sex"] = "male"                                            # recorded male, no chrY protein: a warning, never a silent pass
    t, _ = qc.run(X, s); t = t.set_index("sample_id")
    assert t.loc["S008", "sex_expr"] == "female" and t.loc["S009", "sex_expr"] == "ambiguous" and t.loc["S009", "flag_sex_ambiguous"] == 1


def cohort_z(n=40, seed=0):
    rng = np.random.default_rng(seed); genes = [f"G{i:03d}" for i in range(300)]
    Z = pd.DataFrame(rng.normal(size=(300, n)), index=genes, columns=[f"S{j:02d}" for j in range(n)])
    mem = pd.DataFrame([{"geneID": g, "COMPLEX": f"CX{k:02d}"} for k in range(60) for g in genes[5 * k: 5 * k + 5]])
    return Z, mem


def long(Z):
    return Z.rename_axis("proteinID").reset_index().melt(id_vars="proteinID", var_name="sampleID", value_name="PROTEIN_ZSCORE")


def test_annotated_complex_size_is_used():
    Z, mem = cohort_z(); mem["N_subunits"] = np.where(mem.COMPLEX == "CX00", "20", "5")
    t, _ = call_complexes(long(Z), mem)
    assert "CX00" not in set(t.complex) and "CX01" in set(t.complex) and t.n_annotated.eq(5).all()   # 5 of 20 subunits is below half


def test_one_member_drives_a_gain_only_when_it_does():
    Z, mem = cohort_z()
    Z.loc[["G005", "G006", "G007", "G008", "G009"], "S01"] = 5.0          # all members up
    Z.loc[["G010", "G011", "G012", "G013", "G014"], "S01"] = [12.0, 0, 0, 0, 0]
    t, _ = call_complexes(long(Z), mem); t = t.set_index(["sample", "complex"])
    assert t.loc[("S01", "CX01"), "complex_single_member_driven"] == 0 and t.loc[("S01", "CX02"), "complex_single_member_driven"] == 1
    assert not (t.call.eq(1) & (t.mean_z > 0)).any()                     # the default rule is for losses


def test_mitocarta_level_one_parents():
    want = {"CI subunits": "OxPhos", "CIV assembly factors": "OxPhos", "Lipid metabolism": "Metabolism", "Metals and cofactors": "Metabolism",
            "mtRNA metabolism": "Mitochondrial central dogma", "Coenzyme Q metabolism": "OxPhos"}
    assert {k: pathway_parent_l1(k) for k in want} == want
