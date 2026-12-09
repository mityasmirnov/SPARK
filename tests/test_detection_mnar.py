import numpy as np
import pandas as pd

from sparkprot.detection import cell_table, tiers
from sparkprot.mnar import classify


def _toy():
    # 2 mixes x 5 samples; gene a absent only in s0 (mates detect), gene b absent in all of mix A, gene c 16-fold low in s5
    cols = [f"s{i}" for i in range(10)]
    M = pd.DataFrame(1000.0, index=["a", "b", "c"] + [f"g{i}" for i in range(20)], columns=cols)
    M.loc["a", "s0"] = np.nan
    M.loc["b", cols[:5]] = np.nan
    M.loc["c", "s5"] = 1000 / 16
    sheet = pd.DataFrame({"sample_id": cols, "mix": ["A"] * 5 + ["B"] * 5, "plex": "10"})
    return M, sheet


def test_detection():
    M, sheet = _toy()
    t = tiers(M)
    assert t.loc["b", "detected_frac"] == 0.5 and t.loc["b", "detection_tiers"] == "d30,d50" and t.loc["a", "highest_tier"] == "d70"
    c = cell_table(M, sheet).set_index(["gene", "sample_id"])
    assert c.loc[("a", "s1"), "n_detected_mix"] == 4 and c.loc[("a", "s1"), "n_samples_mix"] == 5


def test_mnar():
    M, sheet = _toy()
    r = classify(M, sheet).set_index(["gene", "sample_id"])
    assert r.loc[("a", "s0"), "mnar_class"] == "missing_value" and "4/4 mix-mates" in r.loc[("a", "s0"), "mnar_reason"] and r.loc[("a", "s0"), "mnar_flag"]
    assert r.loc[("b", "s0"), "mnar_class"] == "few_mates"  # whole mix lacks it
    assert r.loc[("c", "s5"), "mnar_class"] == "near_absent" and r.loc[("c", "s5"), "near_absent_flag"] and not r.loc[("c", "s5"), "mnar_flag"]
    M2 = M.copy(); M2.loc["a", "s1"] = np.nan  # one mate also lacks it: not every mate quantifies -> not flagged
    r2 = classify(M2, sheet).set_index(["gene", "sample_id"])
    assert r2.loc[("a", "s0"), "mnar_class"] == "missing"
    assert not r.loc[("g0", "s0"), "mnar_flag"]
    # a protein low in a WHOLE mix is not near-absent (that is the mix-mate artefact the cohort-median version flagged)
    M.loc["g1", [f"s{i}" for i in range(5)]] = 1000 / 64
    r = classify(M, sheet).set_index(["gene", "sample_id"])
    assert not r.loc[("g1", "s0"), "mnar_flag"]
