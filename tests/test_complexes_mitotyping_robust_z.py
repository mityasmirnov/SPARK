"""R-parity tests for robust_z_vs_controls (Y7 numeric cutover)."""

from __future__ import annotations

import numpy as np

from sparkprot.complexes.mitotyping import robust_z_vs_controls


def test_robust_z_loo_and_patient_outlier() -> None:
    rng = np.random.default_rng(1)
    M = rng.normal(size=(40, 30))
    samples = [f"S{i}" for i in range(1, 31)]
    ctrl = [f"S{i}" for i in range(1, 21)]
    M[0, 24] = 50.0  # patient outlier S25
    Z, meta = robust_z_vs_controls(M, samples, ctrl, return_meta=True)
    assert Z[0, 24] > 10
    # patient outlier must not shift control center
    M2 = M.copy()
    M2[0, 24] = 500.0
    _Z2, meta2 = robust_z_vs_controls(M2, samples, ctrl, return_meta=True)
    np.testing.assert_allclose(meta["center"], meta2["center"], equal_nan=True)
    # LOO for control S5 (index 4)
    others = [j for j, s in enumerate(samples) if s in ctrl and s != "S5"]
    Cl = M[1, others]
    med = float(np.median(Cl))
    mad = float(np.median(np.abs(Cl - med)))
    s = max(1.4826 * mad, float(meta["scale_floor"]))
    expect = (M[1, 4] - med) / s
    np.testing.assert_allclose(Z[1, 4], expect, rtol=0, atol=1e-9)


def test_zero_mad_pathway_uncalibrated() -> None:
    rng = np.random.default_rng(0)
    M = rng.normal(size=(5, 20))
    samples = [f"S{i}" for i in range(1, 21)]
    ctrl = [f"S{i}" for i in range(1, 16)]
    M[2, :15] = 2.0  # zero variance in controls
    M[2, 17] = 2.6
    Z, meta = robust_z_vs_controls(M, samples, ctrl, return_meta=True)
    assert bool(meta["uncalibrated"][2])
    assert np.all(np.isnan(Z[2, :]))
    assert not np.any(np.isinf(Z))


def test_twopass_reference_rref_shape_and_abs_log2_z() -> None:
    from sparkprot.complexes.mitotyping import twopass_reference, run_mitotyping_layers

    rng = np.random.default_rng(2)
    n_genes, n_samp = 30, 40
    expr = np.exp(rng.normal(size=(n_genes, n_samp)))
    genes = [f"G{i}" for i in range(n_genes)]
    samples = [f"S{i}" for i in range(n_samp)]
    g2p = [
        {"Gene": genes[i], "Pathway": f"P{i // 5}"}
        for i in range(n_genes)
    ]
    # force an outlier pathway score later via gene boost
    expr[0, -1] *= 50
    tidy = run_mitotyping_layers(
        expr, genes, samples, g2p, samples, modality="protein", min_genes=3, reference_mode="twopass"
    )
    assert tidy
    assert any(r.get("abs_Z") is not None for r in tidy)
    tp = twopass_reference(
        np.exp(rng.normal(size=(8, 40))),
        [f"P{i}" for i in range(8)],
        min_ref=20,
    )
    assert tp["Rref"].shape == (8, 8)
    assert np.all(np.isnan(np.diag(tp["Rref"])))


def test_scaled_t_padj_attaches_when_ge8_controls() -> None:
    """Y7: leave-one-control-out scaled-t padj on rel_Z when ≥8 controls."""
    from sparkprot.complexes.mitotyping import run_mitotyping_layers

    rng = np.random.default_rng(7)
    n_genes, n_samp = 24, 20
    expr = np.exp(rng.normal(size=(n_genes, n_samp)))
    genes = [f"G{i}" for i in range(n_genes)]
    samples = [f"S{i}" for i in range(n_samp)]
    controls = samples[:12]
    g2p = [{"Gene": genes[i], "Pathway": f"P{i // 4}"} for i in range(n_genes)]
    tidy = run_mitotyping_layers(
        expr,
        genes,
        samples,
        g2p,
        controls,
        modality="protein",
        min_genes=3,
        reference_mode="twopass",
    )
    assert tidy
    assert any(r.get("rel_padj_emp") is not None for r in tidy)
    assert all(r.get("null_method") == "scaled_t_loo" for r in tidy if r.get("rel_padj_emp") is not None)


def test_scaled_t_skipped_below_8_controls() -> None:
    from sparkprot.complexes.mitotyping import run_mitotyping_layers

    rng = np.random.default_rng(8)
    n_genes, n_samp = 24, 12
    expr = np.exp(rng.normal(size=(n_genes, n_samp)))
    genes = [f"G{i}" for i in range(n_genes)]
    samples = [f"S{i}" for i in range(n_samp)]
    controls = samples[:5]
    g2p = [{"Gene": genes[i], "Pathway": f"P{i // 4}"} for i in range(n_genes)]
    tidy = run_mitotyping_layers(
        expr,
        genes,
        samples,
        g2p,
        controls,
        modality="protein",
        min_genes=3,
        reference_mode="twopass",
    )
    assert tidy
    assert all(r.get("rel_padj_emp") is None for r in tidy)
