import numpy as np
import pandas as pd
import pytest

from sparkprot.batch import correct


def synth(ref_col="is_bridge"):
    rng = np.random.default_rng(0)
    G, mixes, per = 300, 4, 8
    rows, cols = [], {}
    base = rng.normal(20, 2, G)
    for m in range(mixes):
        u = rng.normal(0, 0.7, G)  # mix effect, also in the reference channel
        for i in range(per):
            sid = f"M{m}_{i}"
            cols[sid] = 2 ** (base + u + rng.normal(0, 0.2, G))
            rows.append({"sample_id": sid, "mix": f"m{m}", ref_col: i == 0})
    M = pd.DataFrame(cols, index=[f"G{g}" for g in range(G)])
    M.iloc[5, 8] = np.nan  # protein 5 missing in mix 1's reference: fallback to the batch mean
    return M, pd.DataFrame(rows)


@pytest.mark.parametrize("mode,col", [("bridge_rowshift", "is_bridge"), ("pooled_reference", "is_pool")])
def test_rowshift_removes_mix_effect(mode, col):
    M, sheet = synth(col)
    out, qc = correct(M, sheet, mode)
    L0, L1 = np.log2(M), np.log2(out)
    by_mix = lambda L: L.T.groupby(sheet.set_index("sample_id").mix.reindex(L.columns).to_numpy()).mean().T.std(axis=1).median()  # noqa: E731
    assert by_mix(L1) < 0.3 * by_mix(L0) and qc["input_changed"] and qc["reference_channels"] == 4
    assert np.isfinite(L1.iloc[5, 9]) and np.isnan(L1.iloc[5, 8])


def test_default_leaves_input():
    M, sheet = synth()
    out, qc = correct(M, sheet, "mix_median_z")
    assert out is M and not qc["input_changed"]
