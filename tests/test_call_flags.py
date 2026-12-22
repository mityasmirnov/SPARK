import numpy as np
import pandas as pd
import pytest
from scipy import stats

from sparkprot.call_flags import flag

SAMPLES = [f"S{j}" for j in range(20)]
SHEET = pd.DataFrame({"sample_id": SAMPLES, "mix": ["a"] * 10 + ["b"] * 10})


def summary(Z, dist="gaussian", df=None):
    t = Z.rename_axis(index="proteinID", columns="sampleID").stack().rename("PROTEIN_ZSCORE").dropna().reset_index()
    z = t.PROTEIN_ZSCORE.abs()
    t["PROTEIN_LOG2FC"] = t.PROTEIN_ZSCORE / 5
    t["PROTEIN_PVALUE"] = 2 * (stats.norm.sf(z) if df is None else stats.t.sf(z, t.proteinID.map(df)))
    t["PROTEIN_PADJ"] = t.groupby("sampleID").PROTEIN_PVALUE.transform(lambda p: stats.false_discovery_control(p, method="by"))
    t["PROTEIN_outlier"] = t.PROTEIN_PADJ < 0.1
    return t.assign(pvalDistribution=dist)


def noise(n=200, seed=0):
    return pd.DataFrame(np.random.default_rng(seed).normal(size=(n, 20)), index=[f"G{i}" for i in range(n)], columns=SAMPLES)


def test_centring_changes_the_calls():
    """A whole-mix shift must not be called; a real loss hidden by an opposite mix shift must be."""
    Z = noise()
    Z.loc["G1", SAMPLES[:10]] = -6 + 0.1 * Z.loc["G1", SAMPLES[:10]]    # every sample of mix a low: a mix effect
    Z.loc["G2", SAMPLES[10:]] += 4; Z.loc["G2", "S12"] = -3             # one real loss inside a mix that reads high
    t = summary(Z)
    raw, _ = flag(t, SHEET, centre=False)
    out, qc = flag(t, SHEET)
    r, c = (x.set_index(["proteinID", "sampleID"]).PROTEIN_outlier for x in (raw, out))
    assert r["G1"][SAMPLES[:10]].all() and not c["G1"][SAMPLES[:10]].any()
    assert not r[("G2", "S12")] and c[("G2", "S12")]
    assert qc["z"] == "centred on the batch median" and qc["calls"] == int(out.PROTEIN_outlier.sum()) != qc["calls_uncentred"]


def test_centred_values_follow_the_served_formula():
    t = summary(noise())
    out, _ = flag(t, SHEET)
    Z = t.pivot(index="sampleID", columns="proteinID", values="PROTEIN_ZSCORE")
    mix = SHEET.set_index("sample_id").mix.reindex(Z.index).to_numpy()
    Zc = Z - Z.groupby(mix).transform("median")
    P = 2 * stats.norm.sf(Zc.abs())
    A = np.vstack([stats.false_discovery_control(p, method="by") for p in P])
    for col, M in (("PROTEIN_ZSCORE", Zc.to_numpy()), ("PROTEIN_PVALUE", P), ("PROTEIN_PADJ", A)):
        got = out.pivot(index="sampleID", columns="proteinID", values=col).reindex(index=Z.index, columns=Z.columns).to_numpy()
        np.testing.assert_allclose(got, M, atol=1e-12)
    pd.testing.assert_series_equal(out.PROTEIN_ZSCORE_UNCENTRED, t.PROTEIN_ZSCORE, check_names=False)
    assert np.allclose(out.PROTEIN_LOG2FC, out.PROTEIN_ZSCORE / 5)          # fold change is centred with z


def test_small_and_missing_batches_stay_uncentred():
    sheet = SHEET.assign(mix=["a"] * 10 + ["b"] * 5 + ["few"] * 4 + ["solo"])
    Z = noise(); Z.loc["G3", "S19"] = -9                                    # alone in its mix: centring would erase it
    Z.loc["G4", SAMPLES[3:10]] = np.nan                                     # measured in 3 of the 10 channels of mix a
    out, qc = flag(summary(Z), sheet)
    assert out.set_index(["proteinID", "sampleID"]).PROTEIN_outlier[("G3", "S19")] and qc["samples_not_centred"] == 5
    k = out.set_index(["proteinID", "sampleID"])
    assert (k.PROTEIN_ZSCORE == k.PROTEIN_ZSCORE_UNCENTRED)["G4"][SAMPLES[:3]].all() and not (k.PROTEIN_ZSCORE == k.PROTEIN_ZSCORE_UNCENTRED)["G4"][SAMPLES[10:15]].all()
    none, qc0 = flag(summary(Z), sheet.drop(columns="mix"))
    assert qc0["z"].startswith("not centred") and np.allclose(none.PROTEIN_ZSCORE, summary(Z).PROTEIN_ZSCORE)


def test_t_null_uses_each_proteins_degrees_of_freedom():
    df = pd.Series({f"G{i}": 3.0 + i % 5 for i in range(200)})
    t = summary(noise(), dist="t", df=df)
    with pytest.raises(ValueError, match="fit_parameters"):
        flag(t, SHEET)                                                      # a Gaussian p on a t-scaled z would over-call
    out, _ = flag(t, SHEET, dof=df)
    np.testing.assert_allclose(out.PROTEIN_PVALUE, 2 * stats.t.sf(out.PROTEIN_ZSCORE.abs(), out.proteinID.map(df)))


def test_mixmate_shared():
    Z = noise(50)
    Z.loc["G1", ["S0", "S1", "S2"]] = -4.0                                  # three of ten in mix a: shared, survives the median
    Z.loc["G2", "S12"] = -5.0
    r = flag(summary(Z), SHEET)[0].set_index(["sampleID", "proteinID"])
    assert r.loc[("S0", "G1"), "n_mixmates_also_outlier"] == 2 and r.loc[("S0", "G1"), "mixmate_shared"]
    assert r.loc[("S12", "G2"), "n_mixmates_also_outlier"] == 0 and not r.loc[("S12", "G2"), "mixmate_shared"]


def test_call_stability_interval_moves_with_the_centring():
    Z = noise(60); Z.loc["G1", "S0"] = -7; Z.loc["G2", "S1"] = -7
    t = summary(Z).assign(PROTEIN_ZSCORE_q025=lambda d: d.PROTEIN_ZSCORE - 1, PROTEIN_ZSCORE_q975=lambda d: d.PROTEIN_ZSCORE + 1)
    t.loc[(t.proteinID == "G2") & (t.sampleID == "S1"), "PROTEIN_ZSCORE_q975"] = 0.0
    r, qc = flag(t, SHEET)
    k = r.set_index(["proteinID", "sampleID"])
    assert k.call_stable[("G1", "S0")] and not k.call_stable[("G2", "S1")] and qc["calls_assessed"] == qc["calls"]
    np.testing.assert_allclose(r.PROTEIN_ZSCORE_q975 - r.PROTEIN_ZSCORE_q025, t.PROTEIN_ZSCORE_q975 - t.PROTEIN_ZSCORE_q025)
