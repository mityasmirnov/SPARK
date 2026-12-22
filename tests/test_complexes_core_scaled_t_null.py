"""P5 scaled-*t* LOO null — synthetic edge cases (NA excluded, recorded)."""

from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]

from sparkprot.complexes.scaled_t_null import (  # noqa: E402
    calibrate_relative_z_table,
    fit_scaled_t_null,
    scaled_t_pvalue,
)


def test_fit_scaled_t_ignores_non_finite_and_records_exclusion():
    z = [-2.0, -1.5, None, float("nan"), -1.2] + [-1.0 - 0.05 * i for i in range(30)]
    fit = fit_scaled_t_null(z, tail="left")
    assert fit is not None
    assert fit.n_null >= 20
    assert fit.n_excluded_non_finite >= 2
    p = scaled_t_pvalue(-3.0, fit, tail="left")
    assert p is not None and 0.0 <= p <= 1.0
    assert scaled_t_pvalue(float("nan"), fit) is None


def test_calibrate_skips_when_too_few_controls():
    rows = [
        {
            "SAMPLE_ID": "S1",
            "Pathway": "P1",
            "rel_Z": -2.0,
        }
    ]
    out, meta = calibrate_relative_z_table(rows, ["S1"], tail="left")
    assert meta.get("skipped") is True
    assert "rel_padj_emp" not in out[0]


def test_calibrate_attaches_empirical_pvalues_with_enough_controls():
    rng = np.random.default_rng(0)
    controls = [f"C{i:02d}" for i in range(1, 11)]
    case = "CASE_01"
    samples = controls + [case]
    pathways = ["Complex I subunits", "TCA cycle", "Fatty acid oxidation"]
    rows = []
    for path in pathways:
        for s in samples:
            # Left-tail calibration uses negative LOO null *Z* (depletion direction).
            if s == case:
                z = -2.5
            else:
                z = float(-abs(rng.normal(0.4, 0.3)))
            if s == "C05" and path == "TCA cycle":
                z = float("nan")
            rows.append({"SAMPLE_ID": s, "Pathway": path, "rel_Z": z})
    out, meta = calibrate_relative_z_table(rows, controls, tail="left")
    assert meta.get("fit") is not None
    assert meta["n_excluded_non_finite"] >= 1
    case_rows = [r for r in out if r["SAMPLE_ID"] == case]
    assert case_rows
    assert all("rel_pvalue_emp" in r for r in case_rows)
    padj = [r["rel_padj_emp"] for r in case_rows if r["rel_padj_emp"] is not None]
    assert padj and all(0 <= q <= 1 for q in padj)


def test_left_tail_p_more_extreme_for_deeper_negative_z():
    z = [-0.5 - 0.03 * i for i in range(40)]
    fit = fit_scaled_t_null(z, tail="left")
    assert fit is not None
    p_mild = scaled_t_pvalue(-1.0, fit, tail="left")
    p_strong = scaled_t_pvalue(-4.0, fit, tail="left")
    assert p_mild is not None and p_strong is not None
    assert p_strong < p_mild


def test_fit_equals_the_scipy_likelihood():
    """The fit uses the t log-density written out; same optimum as with scipy's logpdf, both tails, with non-finite values counted."""
    import math
    import numpy as np
    from scipy import optimize, stats
    from sparkprot.complexes.scaled_t_null import fit_scaled_t_null
    z = np.r_[stats.t.rvs(4, scale=1.3, size=3000, random_state=0), np.nan, np.inf]
    for tail, x in (("left", z[np.isfinite(z) & (z < 0)]), ("right", z[np.isfinite(z) & (z > 0)])):
        best = min(((o.fun, d, math.exp(o.x)) for d in range(2, 31)
                    for o in [optimize.minimize_scalar(lambda a, d=d: -np.sum(stats.t.logpdf(x / math.exp(a), df=d) - a), bounds=(-3, 3), method="bounded")]))
        f = fit_scaled_t_null(z, tail=tail)
        assert f.df == best[1] and abs(f.scale - best[2]) < 1e-6 and f.n_null == len(x) and f.n_excluded_non_finite == 2
    assert fit_scaled_t_null([None, "x", -1.0] + [-0.5] * 30).n_excluded_non_finite == 2      # lists with missing values still work
