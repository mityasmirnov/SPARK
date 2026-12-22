"""Defects between modules found by the completeness check of 2026-12-22: each test fails on the code before the fix."""
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from sparkprot import io_external as ie, qc
from sparkprot.cli import main

D = Path(__file__).parent / "data"


def merge(tmp_path, mats, sheet, monkeypatch):
    monkeypatch.chdir(tmp_path); sheet.to_csv("s.csv", index=False)
    for k, M in mats.items():
        M.rename_axis("gene").to_parquet(f"{k}.matrix.parquet"); pd.DataFrame({"gene": M.index, "search_id": k}).to_csv(f"{k}.genes.tsv", sep="\t", index=False)
    main(["merge", "--matrices", *[f"{k}.matrix.parquet" for k in mats], "--genes", *[f"{k}.genes.tsv" for k in mats], "--samplesheet", "s.csv", "--prefix", "c"])


def two(genes_b="G", mix_b="m1", chan_b=(1, 2)):
    A = pd.DataFrame(1.0, index=[f"G{i}" for i in range(5)], columns=["A1", "A2"]); B = pd.DataFrame(1.0, index=[f"{genes_b}{i}" for i in range(5)], columns=["B1", "B2"])
    s = pd.DataFrame({"sample_id": ["A1", "A2", "B1", "B2"], "search_id": ["a", "a", "b", "b"], "run_label": "r", "channel": [1, 2, *chan_b], "mix": ["m1", "m1", mix_b, mix_b]})
    return {"a": A, "b": B}, s


def test_merge_stops_when_two_mixes_carry_one_label(tmp_path, monkeypatch):
    with pytest.raises(ValueError, match="m1"):
        merge(tmp_path, *two(), monkeypatch)
    merge(tmp_path, *two(mix_b="m2"), monkeypatch)
    merge(tmp_path, *two(chan_b=(3, 4)), monkeypatch)                        # one mix measured in two searches: other channels


def test_merge_stops_when_the_gene_keys_differ(tmp_path, monkeypatch):
    with pytest.raises(ValueError, match="share no gene"):
        merge(tmp_path, *two(genes_b="SYMBOL", mix_b="m2"), monkeypatch)


def test_imputed_cells_are_never_called(tmp_path):
    rng = np.random.default_rng(0); g = [f"G{i:03d}" for i in range(200)]; s = [f"S{j}" for j in range(8)]
    Z = pd.DataFrame(rng.normal(size=(200, 8)) * 0.5, index=g, columns=s); Z.iloc[0, 0] = -9.0; Z.iloc[1, 1] = -9.0
    M = pd.DataFrame(1.0, index=g, columns=s); M.iloc[0, 0] = np.nan             # filled in by the imputation, then "called"
    t = Z.rename_axis("proteinID").reset_index().melt(id_vars="proteinID", var_name="sampleID", value_name="PROTEIN_ZSCORE").assign(PROTEIN_outlier=False)
    t.to_csv(tmp_path / "p.csv", index=False); M.to_parquet(tmp_path / "m.parquet"); pd.DataFrame({"sample_id": s, "run_label": "r", "channel": range(8), "mix": "m1"}).to_csv(tmp_path / "s.csv", index=False)
    main(["call-flags", "--scores", str(tmp_path / "p.csv"), "--samplesheet", str(tmp_path / "s.csv"), "--measured", str(tmp_path / "m.parquet"), "--out", str(tmp_path / "c.csv")])
    c = pd.read_csv(tmp_path / "c.csv"); assert len(c) == 1599 and list(c[c.PROTEIN_outlier].proteinID) == ["G001"]


def test_spectronaut_report_with_two_quantities(tmp_path):
    pd.DataFrame({"PG.ProteinGroups": ["P1", "P2"], "PG.Genes": ["A", "B"], "[1] x.raw.PG.Quantity": [1.0, np.nan], "[1] x.raw.PG.MS2Quantity": [5.0, np.nan]}).to_csv(tmp_path / "r.csv", index=False)
    X = ie.read_spectronaut_wide(tmp_path / "r.csv").X
    assert list(X.columns) == ["x"] and X.iloc[0, 0] == 5.0


def test_identification_rate_is_matched_by_the_experiment_name():
    X = pd.DataFrame(2.0 ** np.random.default_rng(0).normal(20, 1, (50, 40)), columns=[f"S{j:02d}" for j in range(40)])
    s = pd.DataFrame({"sample_id": X.columns, "run_label": np.repeat([f"TMT_batch{k}" for k in range(4)], 10), "mix": np.repeat([f"m{k}" for k in range(4)], 10)})
    t, _ = qc.run(X, s, msms=pd.DataFrame({"experiment": [f"TMT_batch{k}" for k in range(4)], "msms_id_rate": [0.31, 0.30, 0.32, 0.03]}))
    assert t.flag_mix_id_rate.notna().all() and set(t[t.flag_mix_id_rate == 1].experiment) == {"m3"}


def test_copies_do_not_depend_on_which_group_is_largest(tmp_path):
    """Two groups of one gene (50 and 100 kDa): the copies are the sum over the groups, whatever their order."""
    from sparkprot.absq import copies_per_cell, intensity_per_kda
    from sparkprot.io_maxquant import read_protein_groups
    from sparkprot.schema import validate_samples
    ids = [f"ENSP{i:011d}.1|ENST{i:011d}.1|ENSG00000000001.1|x|y|S|100" for i in (1, 2)]
    pd.DataFrame({"id": [0, 1], "Protein IDs": ids, "Majority protein IDs": ids, "Razor + unique peptides": 5, "Mol. weight [kDa]": [50.0, 100.0],
                  "Reporter intensity corrected 1 r": [100.0, 90.0], "Reporter intensity corrected 2 r": [100.0, 300.0]}).to_csv(tmp_path / "p.txt", sep="\t", index=False)
    s = read_protein_groups(tmp_path / "p.txt", validate_samples(pd.DataFrame({"sample_id": ["A", "B"], "run_label": "r", "channel": ["1", "2"]})))
    C = copies_per_cell(intensity_per_kda(s), pd.Series({"A": 1.0, "B": 1.0}))
    assert C.loc["ENSG00000000001", "B"] / C.loc["ENSG00000000001", "A"] == pytest.approx((100 / 50 + 300 / 100) / (100 / 50 + 90 / 100))


def test_pipeline_pins_and_filters():
    root = Path(__file__).parents[1]
    assert "report_all: True" in (root / "modules/local/protrider/fit/main.nf").read_text()
    assert "!meta.exclude" in (root / "subworkflows/local/utils_nfcore_spark_pipeline/main.nf").read_text()
