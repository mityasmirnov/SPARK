import numpy as np
import pandas as pd

from sparkprot.coverage import curve, levels, mechanism


def synth():
    rng = np.random.default_rng(0)
    G, S = 200, 40
    p = np.linspace(0.05, 1.0, G)[:, None]                      # protein-wise detection probability
    M = pd.DataFrame(np.where(rng.random((G, S)) < p, 2 ** rng.normal(20, 1, (G, S)), np.nan), columns=[f"S{j}" for j in range(S)])
    plex = pd.Series(["P10"] * 20 + ["P11"] * 20, index=M.columns)
    mix = pd.Series([f"m{j // 10}" for j in range(S)], index=M.columns)
    M.iloc[0:5, 0:10] = np.nan                                  # proteins 0-4 absent in all of mix m0: mix-wide
    return M, plex, mix


def test_levels_mechanism_curve():
    M, plex, mix = synth()
    L = levels(M, plex).set_index("group")
    assert list(L.index) == ["all", "P10", "P11"] and L.loc["all", "proteins_d70"] <= L.loc["all", "proteins_d50"] <= L.loc["all", "proteins_d30"]
    m = mechanism(M, mix).set_index("mechanism")
    assert abs(m.share_of_missing.sum() - 1) < 1e-9 and m.cells.iloc[0] >= 50
    C = curve(M, plex, draws=10)
    a = C[(C.group == "all") & (C.level == "d70")].set_index("N")
    assert a.index.max() == 40 and a.loc[40, "draws"] == 1 and a.loc[5, "proteins_p05"] <= a.loc[5, "proteins_p95"]
    assert set(C.group) == {"all", "P10", "P11"}
