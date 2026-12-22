"""Defects found in the review of 2026-12-22 (callers): each test fails on the code before the fix."""
import numpy as np
import pandas as pd
import pytest

from sparkprot import batch, impute, mixfit
from sparkprot.call_flags import centre_on_batch
from sparkprot.complex_calls import call_complexes
from sparkprot.limma_outlier import call as limma


def tmt(n_mix=8, per_mix=8, genes=600, mix_sd=0.6, seed=0, df=5, bridges=()):
    """log2 = gene + mix effect + t noise; one bridge channel in the mixes listed in `bridges`."""
    rng = np.random.default_rng(seed); mu = rng.normal(20, 2, genes); u = rng.normal(0, mix_sd, (genes, n_mix)); cols, rows = {}, []
    for m in range(n_mix):
        for k in range(per_mix):
            cols[f"M{m}_{k}"] = mu + u[:, m] + 0.2 * rng.standard_t(df, genes); rows.append((f"M{m}_{k}", f"m{m}", False))
        if m in bridges:
            cols[f"M{m}_b"] = mu + u[:, m] + 0.1 * rng.normal(size=genes); rows.append((f"M{m}_b", f"m{m}", True))
    M = 2.0 ** pd.DataFrame(cols, index=[f"G{i:04d}" for i in range(genes)])
    return M, pd.DataFrame(rows, columns=["sample_id", "mix", "is_bridge"])


def calls(t):
    return t.groupby("sampleID").PROTEIN_outlier.sum()


def test_mixfit_keeps_the_size_of_a_strong_loss():
    M, s = tmt(n_mix=20)
    M.iloc[7, 3] /= 2 ** 6
    t, _ = mixfit.call(M, s); r = t[(t.sampleID == M.columns[3]) & (t.proteinID == "G0007")].iloc[0]
    assert r.PROTEIN_ZSCORE < -15 and r.PROTEIN_outlier                      # was cut at about -6 and never called
    assert abs(r.PROTEIN_ZSCORE_CAPPED) < 12                                 # the complex score uses the capped value: one member cannot carry a complex
    same = t[t.PROTEIN_ZSCORE.abs() < 3]
    assert np.allclose(same.PROTEIN_ZSCORE, same.PROTEIN_ZSCORE_CAPPED, atol=0.2)


def test_mixfit_sample_alone_in_its_mix():
    M, s = tmt(n_mix=10, bridges=range(10))
    gone = [f"M0_{k}" for k in range(1, 8)] + [f"M1_{k}" for k in range(1, 8)] + ["M1_b"]
    M, s = M.drop(columns=gone), s[~s.sample_id.isin(gone)]                  # M0_0 has only its bridge, M1_0 has nobody
    t, qc = mixfit.call(M, s); c = calls(t)
    assert "M1_0" not in c.index and qc["samples_not_testable"] == 1         # nothing to separate its mix effect from: no z instead of hundreds of calls
    assert c["M0_0"] <= 5


def test_mixfit_one_bridge_is_not_worse_than_none():
    M, s = tmt(n_mix=16, bridges=(0,))
    z = lambda sh: mixfit.call(M, sh, k=0)[1]["within_mix_r_mixfit"]  # noqa: E731
    assert abs(z(s) - z(s.assign(is_bridge=False)[~s.is_bridge])) < 0.05     # was about +0.8: the mix effect stayed in


def test_limma_samples_without_a_mix():
    M, s = tmt(n_mix=4)
    full, _ = limma(M, s)
    part, qc = limma(M, s.assign(mix=s.mix.where(~s.sample_id.isin(["M0_0"]))))
    assert "M0_0" not in set(part.sampleID) and qc["samples_without_label"] == 1
    a, b = (x[x.sampleID == "M3_1"].set_index("proteinID").PROTEIN_ZSCORE for x in (full, part))
    assert np.abs(a - b).max() < 0.2                                         # the last mix was changed by the unlabelled sample
    none, qc = limma(M, s.assign(mix=np.nan))
    assert qc["covariate"] == "none" and none.sampleID.nunique() == 32


def test_limma_without_a_protein_measured_everywhere():
    M, s = tmt(n_mix=4); M["M0_0"] = np.nan                                  # one blank channel
    t, qc = limma(M, s)
    assert t.sampleID.nunique() == 31 and len(t) == 31 * 600 and qc["proteins_for_size_factors"] == 600


def test_rowshift_brings_mixes_without_a_bridge_to_the_same_level():
    M, s = tmt(n_mix=8, bridges=range(4), mix_sd=1.0)
    out, _ = batch.correct(M, s, "bridge_rowshift"); L = np.log2(out)
    lv = L.loc[:, ~s.is_bridge.to_numpy()].T.groupby(s.mix[~s.is_bridge].to_numpy()).mean().T
    assert np.abs(lv[["m0", "m1", "m2", "m3"]].mean(axis=1) - lv[["m4", "m5", "m6", "m7"]].mean(axis=1)).median() < 0.1
    out, _ = batch.correct(M, s.assign(mix=s.mix.where(s.sample_id != "M7_0")), "bridge_rowshift")
    np.testing.assert_allclose(out["M7_0"], M["M7_0"])                       # no batch: left as it is


def test_small_cohort_imputation_is_not_the_gene_mean_under_another_name():
    M, _ = tmt(n_mix=2, per_mix=10); M = M.mask(np.random.default_rng(1).random(M.shape) < 0.1)
    F, miss = impute.impute(M, "svd"); mean = np.log2(M).mean(axis=1)
    assert np.abs((np.log2(F).sub(mean, axis=0)).to_numpy()[miss.to_numpy()]).max() > 0.05
    with pytest.raises(ValueError, match="30 samples"):
        impute.impute(M, "missforest")


def test_the_protrider_config_sets_the_calls():
    rng = np.random.default_rng(0); n = 200
    t = pd.DataFrame({"sampleID": np.repeat([f"S{j}" for j in range(8)], n), "proteinID": [f"G{i}" for i in range(n)] * 8, "PROTEIN_ZSCORE": rng.normal(size=8 * n) * 1.6})
    t["PROTEIN_outlier"] = False; b = pd.Series("m1", index=t.index)
    k = lambda **kw: int(centre_on_batch(t, b, **kw)[0].PROTEIN_outlier.sum())  # noqa: E731
    assert k(padj_cutoff=0.01) < k(padj_cutoff=0.1) < k(padj_cutoff=0.1, method="bh")
    left = centre_on_batch(t, b, sided="left")[0]
    assert left[left.PROTEIN_outlier].PROTEIN_ZSCORE.max() < 0


def test_config_file_is_read(tmp_path):
    from sparkprot.cli import protrider_config
    (tmp_path / "c.yml").write_text("outlier_threshold: 0.1\npval_adj: 'by' # Options: by, bh\npval_sided: 'two-sided'\noutlier_threshold: 0.05\n")
    assert protrider_config(tmp_path / "c.yml") == {"padj_cutoff": 0.05, "method": "by", "sided": "two-sided"} and protrider_config(None) == {}


def test_small_cohort_says_that_the_default_complex_rule_cannot_call():
    rng = np.random.default_rng(0); genes = [f"G{i}" for i in range(300)]
    mem = pd.DataFrame([{"geneID": g, "COMPLEX": f"C{k}"} for k in range(60) for g in genes[5 * k:5 * k + 5]])
    for n, warn in ((9, True), (40, False)):
        Z = pd.DataFrame(rng.normal(size=(300, n)), index=genes, columns=[f"S{j}" for j in range(n)])
        _, qc = call_complexes(Z.rename_axis("proteinID").reset_index().melt(id_vars="proteinID", var_name="sampleID", value_name="PROTEIN_ZSCORE"), mem)
        assert ("warning" in qc) == warn
