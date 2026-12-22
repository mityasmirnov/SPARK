"""The sample sheet as users write it: blanks, missing optional columns, numeric ids. Every step must treat them the same way."""
import numpy as np
import pandas as pd

from sparkprot.cli import _summary, read_sheet
from sparkprot.schema import label


def write(tmp_path, text, name="s.csv"):
    (tmp_path / name).write_text(text); return tmp_path / name


def test_text_is_stripped_and_blank_means_missing(tmp_path):
    s = read_sheet(write(tmp_path, "sample_id,search_id,run_label,channel,mix,family,exclude,is_bridge,is_pool\n"
                                   "A , s1 ,,1, m1 ,, TRUE ,false ,yes\nB,s1,,2, ,F1,,, \n"))
    assert list(s.sample_id) == ["A", "B"] and list(s.search_id) == ["s1", "s1"] and list(s.run_label) == ["", ""]
    assert list(s.exclude) == [True, False] and not s.is_bridge.any() and list(s.is_pool) == [True, False]
    assert s["mix"].iloc[0] == "m1" and pd.isna(s["mix"].iloc[1]) and pd.isna(s.family.iloc[0])


def test_label_is_missing_for_a_missing_column_or_sample():
    s = pd.DataFrame({"sample_id": ["A", "B"], "mix": ["m1", np.nan]})
    assert label(s, "mix", ["B", "A", "C"]).isna().tolist() == [True, False, True] and label(s, "plex", ["A"]).isna().all()
    assert label(s, "mix", ["A", "B"], own=True).nunique() == 2 and label(s, "mix", ["A"], own=True).iloc[0] == "m1"


def test_numeric_sample_ids_stay_text(tmp_path):
    f = write(tmp_path, "sampleID,proteinID,PROTEIN_ZSCORE,PROTEIN_outlier\n0001,ENSG1,1.5,True\n0002,ENSG1,,False\n", "calls.csv")
    t = _summary(f)
    assert list(t.sampleID) == ["0001", "0002"] and t.PROTEIN_ZSCORE.dtype.kind == "f"
    from sparkprot.run_summary import calls_table
    assert calls_table({"PROTRIDER": str(f)}).loc["0001", "PROTRIDER"] == 1
