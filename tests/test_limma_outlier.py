import numpy as np
import pandas as pd

from sparkprot.limma_outlier import call


def synth(seed=1):
    """3 mixes of 8 + one bridge each; mix effect sd 0.5, noise sd 0.3; gene G005 4x down in S03."""
    rng = np.random.default_rng(seed)
    G, N = 300, 27
    mix = np.repeat([0, 1, 2], 9)
    L = rng.normal(20, 1, (G, 1)) + rng.normal(0, 0.5, (G, 3))[:, mix] + rng.normal(0, 0.3, (G, N))
    cols = [f"S{j:02d}" for j in range(N)]
    L[5, 3] -= 2
    M = pd.DataFrame(2 ** L, index=[f"G{i:03d}" for i in range(G)], columns=cols)
    sheet = pd.DataFrame({"sample_id": cols, "mix": [f"m{k}" for k in mix], "is_bridge": [j % 9 == 8 for j in range(N)]})
    return M, sheet


def test_planted_outlier_called_with_mix_covariate():
    M, sheet = synth()
    t, qc = call(M, sheet)
    top = t[t.sampleID == "S03"].sort_values("PROTEIN_PVALUE").iloc[0]
    assert top.proteinID == "G005" and top.PROTEIN_outlier and top.PROTEIN_LOG2FC < -1.5
    assert qc["samples"] == 24 and t.PROTEIN_outlier.sum() <= 3  # bridges not fitted; BY at 0.1 on null cells: near zero
    t0, _ = call(M, sheet, covariate=None)
    assert t0[t0.sampleID == "S03"].sort_values("PROTEIN_PVALUE").iloc[0].proteinID == "G005"
