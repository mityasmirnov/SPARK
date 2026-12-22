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


def test_multiqc_files_have_numeric_x_and_the_search_name(tmp_path):
    """MultiQC draws a text x axis as 1, 2, 3 ...; and two searches with the same row names overwrite each other."""
    import numpy as np
    import pandas as pd
    import pytest
    from sparkprot.cli import main
    yaml = pytest.importorskip("yaml")
    M = pd.DataFrame(np.random.default_rng(0).random((30, 12)), index=[f"G{i}" for i in range(30)], columns=[f"S{j}" for j in range(12)])
    M.to_parquet(tmp_path / "m.parquet"); pd.DataFrame({"sample_id": M.columns, "run_label": "r", "channel": range(12), "mix": "m1"}).to_csv(tmp_path / "s.csv", index=False)
    p = str(tmp_path / "searchA.coverage")
    main(["coverage", "--matrix", str(tmp_path / "m.parquet"), "--samplesheet", str(tmp_path / "s.csv"), "--levels", str(tmp_path / "l.tsv"), "--mechanism", str(tmp_path / "me.tsv"),
          "--curve", str(tmp_path / "c.tsv"), "--mqc-prefix", p])
    d = yaml.safe_load(open(p + "_curve_mqc.yaml"))
    assert d["plot_type"] == "linegraph" and list(d["data"]["searchA: all d70"]) == [5, 10, 12]
    assert "searchA: all\t" in open(p + "_levels_mqc.tsv").read()
