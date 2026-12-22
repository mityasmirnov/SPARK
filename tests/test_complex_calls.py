import numpy as np
import pandas as pd

from sparkprot.complex_calls import call_complexes, mitotypes


def synth(n_samples=40, n_genes=300, seed=0):
    """z ~ N(0,1); complex CX007 (8 members) lost in sample S05 (member z -3); single member of CX011 at -8 in S09; pathways of 10-30 genes."""
    rng = np.random.default_rng(seed)
    genes = [f"G{i:03d}" for i in range(n_genes)]; samples = [f"S{j:02d}" for j in range(n_samples)]
    Z = pd.DataFrame(rng.normal(size=(n_genes, n_samples)), index=genes, columns=samples)
    mem = []
    for k in range(80):
        for g in rng.choice(genes, rng.integers(3, 12), replace=False):
            mem.append({"geneID": g, "COMPLEX": f"CX{k:03d}"})
    mem = pd.DataFrame(mem)
    Z.loc[mem.geneID[mem.COMPLEX == "CX007"], "S05"] = -3.0
    Z.loc[mem.geneID[mem.COMPLEX == "CX011"].iloc[0], "S09"] = -8.0
    summ = Z.rename_axis("proteinID").reset_index().melt(id_vars="proteinID", var_name="sampleID", value_name="PROTEIN_ZSCORE")
    path = pd.DataFrame([{"Gene": g, "Pathway": f"P{k}"} for k in range(12) for g in rng.choice(genes, rng.integers(10, 30), replace=False)])
    sheet = pd.DataFrame({"sample_id": samples, "plex": ["p1"] * 20 + ["p2"] * 20})
    return summ, mem, path, sheet


def test_planted_complex_called_and_null_calibrated():
    summ, mem, _, sheet = synth()
    t, qc = call_complexes(summ, mem, plex=sheet.set_index("sample_id").plex, failed={"S30"})
    hit = t[(t["sample"] == "S05") & (t.complex == "CX007")].iloc[0]
    assert hit.complex_call == 1 and hit.complex_z < -2 and hit.complex_single_member_driven == 0
    assert qc["calls"] <= 6  # null cells: about nominal at padj < 0.1
    assert 0.02 < qc["cells_p_lt_0.05"] < 0.09
    assert t.loc[t["sample"] == "S30", "complex_call"].sum() == 0 and t.loc[t["sample"] == "S30", "complex_call_withheld"].eq(1).all()
    assert hit.call == 1 and hit.complex_n_down == hit.n_quantified        # the optimised rule calls the planted loss too
    assert t.call.sum() <= 3
    one = t[(t["sample"] == "S09") & (t.complex == "CX011")].iloc[0]
    assert one.call == 0
    assert one.complex_call == 0 or one.complex_single_member_driven == 1  # one member never passes as a clean complex call


def test_mitotypes_shape():
    summ, _, path, _ = synth()
    m = mitotypes(summ, path)
    assert {"sample", "pathway", "score_rel", "score_abs", "rank_rel"} <= set(m.columns) and m["sample"].nunique() == 40


def test_leave_one_out_median_and_mad_equal_brute_force():
    """The closed form gives what recomputing the median and MAD without each sample gives: odd and even counts, ties, missing values, 0-3 values."""
    from sparkprot.complex_calls import _rob, _rob_loo
    rng = np.random.default_rng(1)
    M = rng.normal(size=(60, 23))
    M[rng.random(M.shape) < 0.3] = np.nan
    M[:10] = np.round(M[:10])                    # ties
    for k in range(4):
        M[10 + k] = np.nan; M[10 + k, :k] = [1.0, 5.0, 2.0][:k]
    M[14] = 3.0                                  # constant
    c, s = _rob_loo(M)
    with np.errstate(all="ignore"):
        for j in range(M.shape[1]):
            c0, s0 = _rob(np.delete(M, j, axis=1))
            np.testing.assert_allclose(c[:, j], c0[:, 0], rtol=0, atol=1e-12)
            np.testing.assert_allclose(s[:, j], s0[:, 0], rtol=0, atol=1e-12)
