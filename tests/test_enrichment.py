import numpy as np
import pandas as pd
from scipy.stats import hypergeom

from sparkprot.enrichment import ora, ora_protrider, ranks_per_sample, read_gmt

UNIVERSE = [f"G{i}" for i in range(100)]
SETS = {"PLANTED": {f"G{i}" for i in range(10)}, "OTHER": {f"G{i}" for i in range(50, 70)}, "TINY": {"G1", "G2"}}


def test_ora_planted_set_and_exact_p():
    t = ora([f"G{i}" for i in range(8)] + ["G90", "G91"], UNIVERSE, SETS, min_size=5)
    top = t.iloc[0]
    assert top.gene_set == "PLANTED" and top.overlap == 8 and "TINY" not in set(t.gene_set)
    assert np.isclose(top.p_value, hypergeom.sf(7, 100, 10, 10))  # P(X >= 8)
    assert t.loc[t.gene_set == "OTHER", "overlap"].iloc[0] == 0 and t.loc[t.gene_set == "OTHER", "p_value"].iloc[0] == 1.0
    assert (t.p_adjust >= t.p_value).all()


def test_universe_restricts_sets_and_selection():
    t = ora(["G1", "G2", "G3", "X_not_tested"], [f"G{i}" for i in range(6)] + [f"G{i}" for i in range(50, 60)], SETS, min_size=5)
    p = t.set_index("gene_set")
    assert p.at["PLANTED", "set_size"] == 6 and p.at["PLANTED", "n_selected"] == 3 and p.at["PLANTED", "universe_size"] == 16


def test_ora_per_sample_by_direction_and_ranks(tmp_path):
    rows = []
    for s in ("S1", "S2"):
        for i, g in enumerate(UNIVERSE):
            z = -5.0 if (s == "S1" and i < 8) else (4.0 if (s == "S2" and 50 <= i < 58) else 0.1)
            rows.append({"sampleID": s, "proteinID": g, "PROTEIN_ZSCORE": z, "PROTEIN_outlier": "TRUE" if abs(z) > 3 else "FALSE"})
    summ = pd.DataFrame(rows)
    t = ora_protrider(summ, SETS)
    top = t.sort_values("p_value").groupby(["sample", "direction"]).head(1).set_index(["sample", "direction"]).gene_set
    assert top[("S1", "down")] == "PLANTED" and top[("S2", "up")] == "OTHER" and ("S1", "up") not in top.index
    r = ranks_per_sample(summ)
    assert list(r.columns) == ["sample", "gene", "stat"] and len(r) == 200
    gmt = tmp_path / "s.gmt"; gmt.write_text("PLANTED\tdesc\tG0\tG1\tG2\n")
    assert read_gmt(gmt) == {"PLANTED": {"G0", "G1", "G2"}}


def test_cli_ora_and_ranks(tmp_path):
    from sparkprot.cli import main
    rows = [{"sampleID": "S1", "proteinID": g, "PROTEIN_ZSCORE": (-5.0 if i < 8 else 0.1), "PROTEIN_outlier": ("TRUE" if i < 8 else "FALSE")} for i, g in enumerate(UNIVERSE)]
    pd.DataFrame(rows).to_csv(tmp_path / "protrider_summary.csv", index=False)
    (tmp_path / "s.gmt").write_text("".join(f"{k}\td\t" + "\t".join(sorted(v)) + "\n" for k, v in SETS.items()))
    main(["ora", "--gmt", str(tmp_path / "s.gmt"), "--protrider", str(tmp_path / "protrider_summary.csv"), "--out", str(tmp_path / "ora.tsv")])
    t = pd.read_csv(tmp_path / "ora.tsv", sep="\t")
    assert t.sort_values("p_value").gene_set.iloc[0] == "PLANTED" and set(t.direction) == {"down"}
    main(["ranks", "--protrider", str(tmp_path / "protrider_summary.csv"), "--out", str(tmp_path / "ranks.tsv")])
    assert len(pd.read_csv(tmp_path / "ranks.tsv", sep="\t")) == 100
