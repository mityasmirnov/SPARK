import numpy as np
import pandas as pd

from sparkprot.call_flags import flag


def test_mixmate_shared_and_centring():
    rng = np.random.default_rng(0)
    samples = [f"S{j}" for j in range(20)]; mix = ["a"] * 10 + ["b"] * 10
    Z = pd.DataFrame(rng.normal(size=(50, 20)), index=[f"G{i}" for i in range(50)], columns=samples)
    Z.loc["G1", ["S0", "S1", "S2"]] = -4.0          # same gene down in 3 samples of mix a: shared
    Z.loc["G2", "S12"] = -5.0                       # alone in mix b: not shared
    t = Z.stack().rename("PROTEIN_ZSCORE").rename_axis(["proteinID", "sampleID"]).reset_index()
    t["PROTEIN_outlier"] = t.PROTEIN_ZSCORE.abs() > 3.5
    out, qc = flag(t, pd.DataFrame({"sample_id": samples, "mix": mix}))
    r = out.set_index(["sampleID", "proteinID"])
    assert r.loc[("S0", "G1"), "n_mixmates_also_outlier"] == 2 and r.loc[("S0", "G1"), "mixmate_shared"]
    assert r.loc[("S12", "G2"), "n_mixmates_also_outlier"] == 0 and not r.loc[("S12", "G2"), "mixmate_shared"]
    assert pd.isna(r.loc[("S5", "G3"), "mixmate_shared"]) or abs(r.loc[("S5", "G3"), "PROTEIN_ZSCORE"]) > 2
    assert abs(out.groupby([out.sampleID.map(dict(zip(samples, mix))), "proteinID"]).PROTEIN_ZSCORE_MIXCENTRED.median()).max() < 1e-9
    assert qc["calls_mixmate_shared"] == 3
