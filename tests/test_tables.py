import numpy as np
import pandas as pd

from sparkprot import detection, mnar
from sparkprot.tables import clinical_table, full_table


def test_full_table_keeps_unmeasured_cells_and_clinical_words():
    rng = np.random.default_rng(0)
    genes = [f"G{i}" for i in range(40)]; samples = [f"S{j}" for j in range(10)]
    M = pd.DataFrame(2 ** rng.normal(20, 1, (40, 10)), index=genes, columns=samples)
    M.loc["G3", "S2"] = np.nan                                   # one unmeasured cell
    sheet = pd.DataFrame({"sample_id": samples, "mix": ["a"] * 5 + ["b"] * 5})
    det = detection.cell_table(M, sheet); mn = mnar.classify(M, sheet)
    z = rng.normal(size=(40, 10)); z[5, 1] = -6
    summ = pd.DataFrame({"sampleID": np.tile(samples, 40), "proteinID": np.repeat(genes, 10), "PROTEIN_ZSCORE": z.ravel(), "PROTEIN_LOG2FC": z.ravel() / 4})
    summ["PROTEIN_PVALUE"] = 2 * (1 - __import__("scipy").stats.norm.cdf(abs(summ.PROTEIN_ZSCORE)))
    summ["PROTEIN_PADJ"] = np.minimum(summ.PROTEIN_PVALUE * 40, 1); summ["PROTEIN_outlier"] = summ.PROTEIN_PADJ < 0.1
    summ = summ[~((summ.sampleID == "S2") & (summ.proteinID == "G3"))]
    ppm = M / M.sum() * 1e6
    t = full_table(det, mn, summ, sheet, ppm=ppm)
    assert len(t) == 400 and not t.duplicated(["gene", "sample_id"]).any()
    cell = t[(t.gene == "G3") & (t.sample_id == "S2")].iloc[0]
    assert pd.isna(cell.z) and not cell.detected and cell.n_detected == 9
    hit = t[(t.gene == "G5") & (t.sample_id == "S1")].iloc[0]
    assert hit.call_level == "genome-wide" and hit.rank_in_sample == 1 and round(hit.fc_pct, 1) == round(100 * (2 ** -1.5 - 1), 1)
    c = clinical_table(t)
    row = c[(c.gene == "G5") & (c.sample_id == "S1")].iloc[0]
    assert row.rank_in_sample == "1 of 40" and row.detected_overall == "10 of 10" and row.abundance_class == ">= 100 ppm"
