import numpy as np
import pandas as pd
import pytest

from sparkprot.impute import METHODS, impute


@pytest.mark.parametrize("method", [m for m in METHODS if m != "missforest"])
def test_impute_fills_and_keeps_observed(method):
    rng = np.random.default_rng(0)
    L = rng.normal(20, 1.5, (200, 60))
    miss = rng.random(L.shape) < 0.15
    M = pd.DataFrame(np.where(miss, np.nan, 2 ** L), index=[f"G{i}" for i in range(200)], columns=[f"S{j}" for j in range(60)])
    M.iloc[0, :55] = np.nan  # below the detection floor: dropped
    X, mask = impute(M, method, floor=0.3)
    assert "G0" not in X.index and len(X) == 199
    obs = ~mask.to_numpy()
    assert np.allclose(X.to_numpy()[obs], M.loc[X.index].to_numpy()[obs])
    if method != "none":
        assert X.notna().all().all()
    if method == "mindet":  # MinDet fills at the sample's 1 % quantile: below most observed values
        assert (np.log2(X.to_numpy()[~obs]) < 17.5).mean() > 0.9
