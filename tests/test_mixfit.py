import numpy as np
import pandas as pd

from sparkprot.mixfit import call, fit, prepare, within_mix_correlation


def synth(n_genes=300, n_mix=8, per_mix=8, seed=1):
    """Planted: per (gene, mix) effect sd 0.5 seen by the bridge too; sample noise sd 0.3; gene G007 down 8x in sample M3_S2."""
    rng = np.random.default_rng(seed)
    genes = [f"G{i:03d}" for i in range(n_genes)]
    base = rng.normal(20, 2, n_genes)
    cols, rows = {}, []
    for m in range(n_mix):
        u = rng.normal(0, 0.5, n_genes)
        for i in range(per_mix + 1):
            sid = f"M{m}_B" if i == per_mix else f"M{m}_S{i}"
            x = base + u + rng.normal(0, 0.3 if i < per_mix else 0.15, n_genes)
            if sid == "M3_S2":
                x[7] -= 3
            cols[sid] = 2 ** x
            rows.append({"sample_id": sid, "mix": f"mix{m}", "is_bridge": i == per_mix})
    return pd.DataFrame(cols, index=genes), pd.DataFrame(rows)


def test_planted_outlier_and_no_zero_sum():
    M, sheet = synth()
    t, qc = call(M, sheet, k=0)
    top = t.loc[t.sampleID == "M3_S2"].sort_values("PROTEIN_ZSCORE").iloc[0]
    assert top.proteinID == "G007" and top.PROTEIN_outlier and top.PROTEIN_LOG2FC < -1.5
    assert t.PROTEIN_outlier.sum() <= 12  # null: BH 0.1 per sample gives ~0.1 x 64 samples ~ 6 calls; a normal null gave 35
    assert qc["within_mix_r_members_mean"] < -0.08 < qc["within_mix_r_mixfit"]  # members-mean z anti-correlate (~ -1/7); MixFit does not
    assert qc["bridges"] == 8 and qc["samples"] == 64 and set(t.sampleID).isdisjoint({"M0_B"})


def test_bridge_helps_and_pca_runs():
    M, sheet = synth()
    L, mix, br, *_ = prepare(M, sheet)
    z_none, _ = fit(L, mix, br, "none")
    z_blup, _ = fit(L, mix, br, "blup_loo")
    pm = mix[~br]
    assert abs(within_mix_correlation(z_blup, pm)[0]) < within_mix_correlation(z_none, pm)[0]  # mix effect removed
    t, qc = call(M, sheet, k=5)
    assert qc["pca_k"] == 5 and t.loc[(t.sampleID == "M3_S2")].sort_values("PROTEIN_ZSCORE").proteinID.iloc[0] == "G007"


def test_cli(tmp_path):
    from sparkprot.cli import main
    M, sheet = synth()
    M.rename_axis("gene").to_parquet(tmp_path / "m.parquet"); sheet.assign(search_id="s1", search="x", run_label=sheet.mix, channel="1").to_csv(tmp_path / "s.csv", index=False)
    main(["mixfit", "--matrix", str(tmp_path / "m.parquet"), "--samplesheet", str(tmp_path / "s.csv"), "--pca-k", "0", "--out", str(tmp_path / "mixfit_summary.csv"), "--qc", str(tmp_path / "qc.json")])
    t = pd.read_csv(tmp_path / "mixfit_summary.csv")
    assert list(t.columns[:2]) == ["sampleID", "proteinID"] and t.PROTEIN_outlier.any()


def test_no_bridges_still_removes_mix_effect():
    M, sheet = synth()
    sheet = sheet[~sheet.is_bridge].drop(columns="is_bridge")
    t, qc = call(M, sheet, k=0)
    # without the fallback s_u^2 = 0 left the mix effect in (r ~ +0.4); members-only keeps part of the zero-sum (r between -1/(n-1) and 0)
    assert qc["bridges"] == 0 and qc["zero_sum_expectation"] < qc["within_mix_r_mixfit"] < 0.02
    assert t.loc[t.sampleID == "M3_S2"].sort_values("PROTEIN_ZSCORE").proteinID.iloc[0] == "G007"


def test_rarely_detected_proteins_do_not_touch_the_others():
    """The detection filter comes before the sample median and the PCA: proteins that are not tested must not change any z."""
    M, sheet = synth()
    rng = np.random.default_rng(5)
    rare = pd.DataFrame(2 ** rng.normal(14, 1, (200, M.shape[1])), index=[f"R{i}" for i in range(200)], columns=M.columns)
    rare = rare.where(rng.random(rare.shape) < 0.5)          # detected in about half of the samples: below the 70 % default
    a, qa = call(M, sheet, k=5)
    b, qb = call(pd.concat([M, rare]), sheet, k=5)
    assert qa["genes"] == qb["genes"] == len(M)
    np.testing.assert_allclose(a.PROTEIN_ZSCORE, b.PROTEIN_ZSCORE)
