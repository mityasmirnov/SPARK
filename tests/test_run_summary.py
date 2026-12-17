import pandas as pd

from sparkprot.run_summary import calls_table, write_mqc


def test_calls_table_and_mqc(tmp_path):
    a = pd.DataFrame({"sampleID": ["S1", "S1", "S2"], "proteinID": ["G1", "G2", "G1"], "PROTEIN_outlier": [True, False, True], "mixmate_shared": [True, False, False]})
    b = pd.DataFrame({"sampleID": ["S1", "S2", "S2"], "proteinID": ["G1", "G1", "G3"], "PROTEIN_outlier": ["TRUE", "TRUE", "TRUE"]})
    a.to_csv(tmp_path / "p.csv", index=False); b.to_csv(tmp_path / "m.csv", index=False)
    T = calls_table({"PROTRIDER": tmp_path / "p.csv", "MixFit": tmp_path / "m.csv"}, flagged=tmp_path / "p.csv")
    assert T.loc["S2", "MixFit"] == 2 and T.loc["S1", "PROTRIDER"] == 1 and T.loc["S1", "PROTRIDER calls shared with mix-mates"] == 1
    write_mqc(T, tmp_path / "x_mqc.tsv")
    assert (tmp_path / "x_bar_mqc.tsv").read_text().startswith("# id: 'spark_calls_bar'")
