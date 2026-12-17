import numpy as np
import pandas as pd

from sparkprot.absq import common_scale


def test_run_factor_removed_protein_loss_kept():
    rng = np.random.default_rng(0)
    genes = [f"G{i}" for i in range(500)]; runs = [f"R{j}" for j in range(30)]
    L = rng.normal(10, 2, (500, 1)) + rng.normal(0, 0.2, (500, 30))
    L[:, 5] += 1.5                     # run 5: every protein 2.8x higher (histone sum / iBAQ total artefact)
    L[7, 5] -= 3                       # one protein lost in run 5
    L[:60, 9] -= 2                     # run 9: OXPHOS-wide loss (the first 60 genes are the excluded set)
    W = pd.DataFrame(2 ** L, index=genes, columns=runs)
    out, off = common_scale(W, exclude=set(genes[:60]))
    assert abs(off["R5"] - 1.5) < 0.05 and abs(off["R9"]) < 0.05      # the defect does not move its own run's scale
    lo = np.log2(out)
    assert lo.loc["G7", "R5"] - lo.loc["G7"].drop("R5").median() < -2.5  # the single-protein loss survives
    assert abs(np.log2(out.median()).std()) < 0.2
