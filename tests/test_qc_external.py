import numpy as np
import pandas as pd

from sparkprot.qc_external import identity, run_table, summary
from sparkprot.schema import Search


def synth():
    """8 samples in technical triplicate (24 runs) + 6 single controls; sample profiles sd 0.5, replicate noise sd 0.1; 3 % missing."""
    rng = np.random.default_rng(0)
    base = rng.normal(20, 2, (3000, 1))
    cols, rows = {}, []
    for k in range(8):
        prof = rng.normal(0, 0.5, (3000, 1))
        for r in range(3):
            cols[f"run_s{k}_{r}"] = (base + prof + rng.normal(0, 0.1, (3000, 1)))[:, 0]; rows.append({"run": f"run_s{k}_{r}", "sample": f"s{k}"})
    for k in range(6):
        cols[f"run_c{k}"] = (base + rng.normal(0, 0.5, (3000, 1)))[:, 0]; rows.append({"run": f"run_c{k}", "sample": f"c{k}"})
    X = pd.DataFrame(2 ** pd.DataFrame(cols).to_numpy(), columns=list(cols)); X = X.mask(rng.random(X.shape) < 0.03)
    return Search("x", pd.DataFrame({"group_id": X.index.astype(str)}), X, None, {}), pd.DataFrame(rows)


def test_summary_and_identity():
    s, runs = synth()
    sm = summary(s, runs)
    assert sm["runs"] == 30 and sm["samples"] == 14 and not sm["imputed_export"] and 0.02 < sm["missing_share"] < 0.04
    assert sm["tech_replicate_cv_median"] < 0.15
    idn = identity(s, runs)
    assert idn["auc"] > 0.99 and idn["best_match_share"] == 1.0 and idn["replicate_runs"] == 24
    assert len(run_table(s.X)) == 30
