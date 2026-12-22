import numpy as np
import pandas as pd
import pytest

from sparkprot.batch import correct, fit_input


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


def test_one_reference_channel_per_fit():
    """Reference channels are one person measured in every mix: PROTRIDER gets one of them, the best covered."""
    M, sheet = synth()
    M.iloc[:50, 8] = np.nan                                                  # the bridge of mix 1 is the worst covered
    out, qc = fit_input(M, sheet, "mix_median_z")
    refs = set(sheet.sample_id[sheet.is_bridge])
    assert len(refs & set(out.columns)) == 1 and "M1_0" not in out and set(M.columns) - refs <= set(out.columns)
    assert qc["reference_channels_in_fit"] == 1 and qc["reference_channels"] == 4
    pd.testing.assert_frame_equal(out, M[out.columns])                       # values untouched by the default mode
    assert len(refs & set(fit_input(M, sheet, "bridge_rowshift", references_per_fit=0)[0].columns)) == 0
    # the row shift uses every bridge before they are dropped
    a = fit_input(M, sheet, "bridge_rowshift")[0]; b = correct(M, sheet, "bridge_rowshift")[0]
    pd.testing.assert_frame_equal(a, b[a.columns])


def test_no_reference_column_keeps_every_sample():
    M, sheet = synth()
    out, qc = fit_input(M, sheet.drop(columns="is_bridge"), "none")
    assert list(out.columns) == list(M.columns) and qc["reference_channels"] == 0
