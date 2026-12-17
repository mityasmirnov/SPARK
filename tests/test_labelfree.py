import json

import numpy as np
import pandas as pd

from sparkprot.cli import main


def test_spectronaut_search_through_read_matrix_qc(tmp_path):
    rng = np.random.default_rng(0)
    runs = [f"run{j:02d}" for j in range(12)]
    genes = ["RPS4Y1", "DDX3Y", "EIF1AY", "KDM5D"] + [f"G{i}" for i in range(300)]
    L = rng.normal(16, 2, (len(genes), 1)) + rng.normal(0, 0.3, (len(genes), 12))
    L[:4, 6:] -= 6                                    # chrY proteins: runs 6-11 female
    d = {"PG.ProteinGroups": [f"P{i}" for i in range(len(genes))] + ["CON__P9"], "PG.Genes": genes + ["KRT1"], "PG.Qvalue": 0.001}
    for j, r in enumerate(runs):
        d[f"[{j + 1}] {r}.raw.PG.MS2Quantity"] = list(2 ** L[:, j]) + [5.0]
    pd.DataFrame(d).to_csv(tmp_path / "report.csv", index=False)
    sheet = pd.DataFrame({"sample_id": [f"S{j}" for j in range(12)], "search_id": "ext", "search": str(tmp_path / "report.csv"), "run_label": runs,
                          "channel": "0", "mix": ["b1"] * 6 + ["b2"] * 6, "search_format": "spectronaut", "sex": ["male"] * 6 + ["female"] * 5 + ["male"]})
    sheet.to_csv(tmp_path / "s.csv", index=False)
    main(["read", "--protein-groups", str(tmp_path / "report.csv"), "--samplesheet", str(tmp_path / "s.csv"), "--search-id", "ext", "--out", str(tmp_path / "ext.search")])
    assert json.loads((tmp_path / "ext.search" / "meta.json").read_text())["groups_removed"]["contaminant"] == 1
    main(["matrix", "--search", str(tmp_path / "ext.search"), "--out", str(tmp_path / "m.parquet"), "--meta", str(tmp_path / "g.tsv")])
    M = pd.read_parquet(tmp_path / "m.parquet")
    assert list(M.columns) == [f"S{j}" for j in range(12)] and "KRT1" not in M.index and len(M) == 304
    main(["qc", "--matrix", str(tmp_path / "m.parquet"), "--samplesheet", str(tmp_path / "s.csv"), "--out", str(tmp_path / "qc.tsv"),
          "--failed", str(tmp_path / "f.txt"), "--agg", str(tmp_path / "a.json")])
    q = pd.read_csv(tmp_path / "qc.tsv", sep="\t").set_index("sample_id")
    assert q.loc["S11", "sex_expr"] == "female" and q.loc["S11", "qc_status"] == "fail" and q.loc["S0", "sex_expr"] == "male"
    main(["absq", "--search", str(tmp_path / "ext.search"), "--ppm", str(tmp_path / "p.parquet")])
    assert pd.read_parquet(tmp_path / "p.parquet").empty
