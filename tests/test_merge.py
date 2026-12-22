import numpy as np
import pandas as pd

from sparkprot.cli import main


def test_merge_first_search_wins(tmp_path):
    rng = np.random.default_rng(0)
    genes = [f"G{i}" for i in range(20)]
    A = pd.DataFrame(rng.random((20, 3)) + 1, index=genes, columns=["S1", "S2", "S3"])
    B = pd.DataFrame(rng.random((18, 3)) + 5, index=genes[2:], columns=["S3", "S4", "S5"])  # S3 also in the second search: the first wins
    for sid, M in (("sA", A), ("sB", B)):
        M.rename_axis("gene").to_parquet(tmp_path / f"{sid}.matrix.parquet")
        (M / M.sum() * 1e6).rename_axis("gene").to_parquet(tmp_path / f"{sid}.ppm.parquet")
        M.set_axis([f"{g}:PEP{sid}" for g in M.index]).rename_axis("gene").to_parquet(tmp_path / f"{sid}.peptides.parquet")
        pd.DataFrame({"gene": M.index, "search_id": sid, "n_groups": "1"}).to_csv(tmp_path / f"{sid}.genes.tsv", sep="\t", index=False)
    pd.DataFrame({"sample_id": ["S1", "S2", "S3", "S4", "S5"], "search_id": ["sA"] * 3 + ["sB"] * 2, "run_label": "r", "channel": "1"}).to_csv(tmp_path / "s.csv", index=False)
    main(["merge", "--matrices", str(tmp_path / "sB.matrix.parquet"), str(tmp_path / "sA.matrix.parquet"),
          "--genes", str(tmp_path / "sA.genes.tsv"), str(tmp_path / "sB.genes.tsv"), "--ppm", str(tmp_path / "sA.ppm.parquet"), str(tmp_path / "sB.ppm.parquet"),
          "--peptides", str(tmp_path / "sB.peptides.parquet"), str(tmp_path / "sA.peptides.parquet"),
          "--samplesheet", str(tmp_path / "s.csv"), "--prefix", str(tmp_path / "cohort")])
    M = pd.read_parquet(tmp_path / "cohort.matrix.parquet")
    assert list(M.columns) == ["S1", "S2", "S3", "S4", "S5"] and M.loc["G5", "S3"] == A.loc["G5", "S3"] and np.isnan(M.loc["G0", "S4"])
    g = pd.read_csv(tmp_path / "cohort.genes.tsv", sep="\t")
    assert len(g) == 20 and g.set_index("gene").loc["G5", "search_id"] == "sA;sB"
    assert pd.read_parquet(tmp_path / "cohort.ppm_common.parquet").shape == (20, 5)
    P = pd.read_parquet(tmp_path / "cohort.peptides.parquet")   # one peptide matrix, so one peptide fit for the cohort
    assert list(P.columns) == ["S1", "S2", "S3", "S4", "S5"] and len(P) == 38 and np.isnan(P.loc["G5:PEPsB", "S3"])
