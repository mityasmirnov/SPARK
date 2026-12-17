import warnings

import numpy as np
import pandas as pd

from sparkprot.io_external import filter_groups, gene_matrix_by_symbol, read_diann_pg_matrix, read_maxquant_lfq, read_spectronaut_wide


def test_spectronaut(tmp_path):
    f = tmp_path / "sn.csv"
    pd.DataFrame({"PG.ProteinGroups": ["P1", "CON__P2", "P3", "P4;P5"], "PG.Genes": ["A", "B", "C", "D;E"], "PG.Qvalue": [0.001, 0.001, 0.5, 0.002],
                  "[1] r1.raw.PG.MS2Quantity": [10.0, 5.0, 1.0, 3.0], "[2] r2.raw.PG.MS2Quantity": [0.0, 5.0, 1.0, 4.0]}).to_csv(f, index=False)
    s = read_spectronaut_wide(f)
    assert list(s.X.columns) == ["r1", "r2"] and len(s.groups) == 4  # nothing dropped by the reader
    assert np.isnan(s.X.loc["P1", "r2"]) and s.X.loc["P1", "r1"] == 10.0  # 0 -> missing
    t, counts = filter_groups(s, q_max=0.01)
    assert list(t.X.index) == ["P1", "P4;P5"] and counts == {"contaminant": 1, "reverse": 0, "only_by_site": 0, "q_value>0.01": 1}
    assert list(gene_matrix_by_symbol(t).index) == ["A", "D"]


def test_diann(tmp_path):
    f = tmp_path / "report.pg_matrix.tsv"
    pd.DataFrame({"Protein.Group": ["P1", "P2"], "Protein.Ids": ["P1", "P2"], "Genes": ["A", "B"], "N.Sequences": [3, 1],
                  "D:\\runs\\s01.raw": [1.0, np.nan], "/data/runs/s02.mzML": [2.0, 5.0]}).to_csv(f, sep="\t", index=False)
    s = read_diann_pg_matrix(f)
    assert list(s.X.columns) == ["s01", "s02"] and np.isnan(s.X.loc["P2", "s01"])
    assert len(filter_groups(s, min_peptides=2)[0].X) == 1


def test_maxquant_lfq_and_imputed_warning(tmp_path):
    f = tmp_path / "proteinGroups.txt"
    pd.DataFrame({"id": [0, 1, 2], "Protein IDs": ["P1", "REV__P2", "P3"], "Gene names": ["A", "", "C"], "Reverse": ["", "+", ""],
                  "Potential contaminant": ["", "", ""], "Only identified by site": ["", "", "+"], "Razor + unique peptides": [3, 2, 1],
                  "LFQ intensity S1": [1.0, 2.0, 3.0], "LFQ intensity S2": [1.0, 2.0, 3.0]}).to_csv(f, sep="\t", index=False)
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        s = read_maxquant_lfq(f)
    assert any("no missing values" in str(x.message) for x in w) and not s.meta["imputed"]
    t, counts = filter_groups(s)
    assert list(t.X.index) == ["0"] and counts["reverse"] == 1 and counts["only_by_site"] == 1
    assert read_maxquant_lfq(f, imputed=True).meta["imputed"]
