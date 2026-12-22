import numpy as np
import pandas as pd

from sparkprot.peptides import peptide_calls, read_peptides


def test_read_gene_unique_peptides(tmp_path):
    f = tmp_path / "peptides.txt"
    pd.DataFrame({"Sequence": ["AAK", "CCK", "DDK", "EEK", "FFK"],
                  "Proteins": ["x|ENSG00000000001.5|y", "x|ENSG00000000001|y;z|ENSG00000000002|w", "x|ENSG00000000002|y", "REV__x", "CON__x|ENSG00000000003|y"],
                  "Reverse": ["", "", "", "+", ""], "Potential contaminant": ["", "", "", "", "+"],
                  "Reporter intensity corrected 1 r1": [10.0, 5, 0, 1, 1], "Reporter intensity corrected 2 r1": [12.0, 6, 3, 1, 1]}).to_csv(f, sep="\t", index=False)
    s = pd.DataFrame({"sample_id": ["A", "B"], "channel": ["1", "2"], "run_label": ["r1", "r1"]})
    X = read_peptides(f, s)
    assert list(X.index) == ["ENSG00000000001:AAK", "ENSG00000000002:DDK"] and np.isnan(X.loc["ENSG00000000002:DDK", "A"])


def test_simes_gene_call_from_centred_peptides():
    rng = np.random.default_rng(0)
    samples = [f"S{j:02d}" for j in range(30)]
    peps = [f"G{g:03d}:P{k}" for g in range(200) for k in range(3)]
    Z = pd.DataFrame(rng.normal(size=(30, len(peps))), index=samples, columns=peps)
    Z.loc[samples[:15]] += 0.8  # mix shift: removed by the centring
    Z.loc["S04", ["G007:P0", "G007:P1"]] = -7.0
    summ = Z.stack().rename("PROTEIN_ZSCORE").rename_axis(["sampleID", "proteinID"]).reset_index()
    sheet = pd.DataFrame({"sample_id": samples, "mix": ["m1"] * 15 + ["m2"] * 15})
    g, detail, qc = peptide_calls(summ, sheet)
    hit = g[(g.sampleID == "S04") & (g.proteinID == "G007")].iloc[0]
    assert hit.PROTEIN_outlier and hit.n_peptides_tested == 3 and qc["calls"] <= 3
    assert abs(detail.groupby(detail.sampleID.isin(samples[:15])).PEPTIDE_ZSCORE_CENTRED.median()).max() < 0.1


def test_excluded_samples_are_not_read(tmp_path):
    from pathlib import Path
    from sparkprot.cli import main
    d = Path(__file__).parent / "data" / "peptides_synth"
    sheet = pd.read_csv(d / "samplesheet.csv", dtype=str)
    gone = sheet.sample_id.iloc[1]
    sheet.assign(exclude=["true" if x == gone else "" for x in sheet.sample_id]).to_csv(tmp_path / "s.csv", index=False)
    main(["peptides", "--peptides", str(d / "peptides.txt.gz"), "--samplesheet", str(tmp_path / "s.csv"), "--out", str(tmp_path / "p.parquet")])
    X = pd.read_parquet(tmp_path / "p.parquet")
    assert gone not in X.columns and X.shape[1] == len(sheet) - 1
