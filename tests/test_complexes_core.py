"""P5 pipelines: complexes + mitotyping — fixtures, R-01 exclusions, self-check."""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import pyarrow.parquet as pq
import pytest

ROOT = Path(__file__).resolve().parents[1]

from sparkprot.complexes._nulls import parse_float_or_null  # noqa: E402
from sparkprot.complexes._util import read_delimited_table  # noqa: E402
from sparkprot.complexes.evidence import (  # noqa: E402
    run_full_complexes_pipeline,
    write_evidence_complex_parquet,
)
from sparkprot.complexes.fixtures_synth import build_self_check_tables  # noqa: E402
from sparkprot.complexes.mitotyping import (  # noqa: E402
    build_pathway_hierarchy,
    calc_mitoPPS,
    pathway_parent_l1,
    pathway_parent_l2,
    reference_ratio_matrix,
)
from sparkprot.complexes.scores import (  # noqa: E402
    filter_complex_membership,
    p_adjust_by,
    run_complex_outlier_scores,
)
import numpy as np  # noqa: E402

FIX = ROOT / "tests" / "data" / "complexes_synth"


def test_p_adjust_by_monotone_and_bounded():
    p = [0.01, 0.04, 0.03, None, 0.20]
    q = p_adjust_by(p)
    assert q[3] is None
    finite = [x for x in q if x is not None]
    assert all(0 <= x <= 1 for x in finite)
    # ordered p's adjusted q's nondecreasing
    order = sorted((p[i], q[i]) for i in range(len(p)) if p[i] is not None)
    qs = [t[1] for t in order]
    assert qs == sorted(qs) or all(qs[i] <= qs[i + 1] + 1e-12 for i in range(len(qs) - 1))


def test_unobserved_member_excluded_and_stated():
    long_rows = [
        {"SAMPLE_ID": "S1", "geneID": "A", "PROTEIN_LOG2FC": -1.0},
        {"SAMPLE_ID": "S1", "geneID": "B", "PROTEIN_LOG2FC": -1.0},
        # C missing entirely for S1
        {"SAMPLE_ID": "S2", "geneID": "A", "PROTEIN_LOG2FC": 0.0},
        {"SAMPLE_ID": "S2", "geneID": "B", "PROTEIN_LOG2FC": 0.0},
        {"SAMPLE_ID": "S2", "geneID": "C", "PROTEIN_LOG2FC": 0.0},
        {"SAMPLE_ID": "S3", "geneID": "A", "PROTEIN_LOG2FC": 0.1},
        {"SAMPLE_ID": "S3", "geneID": "B", "PROTEIN_LOG2FC": -0.1},
        {"SAMPLE_ID": "S3", "geneID": "C", "PROTEIN_LOG2FC": 0.0},
    ]
    corum = [
        {"geneID": "A", "COMPLEX": "CX", "N_subunits": 3},
        {"geneID": "B", "COMPLEX": "CX", "N_subunits": 3},
        {"geneID": "C", "COMPLEX": "CX", "N_subunits": 3},
    ]
    # S1 has 2/3 ≥ half → kept; C excluded
    pc = filter_complex_membership(long_rows, corum, "PROTEIN_LOG2FC")
    s1 = [r for r in pc if r["SAMPLE_ID"] == "S1"]
    assert len(s1) == 2
    assert {r["geneID"] for r in s1} == {"A", "B"}
    assert s1[0]["n_excluded"] == 1
    assert "unobserved" in s1[0]["exclusion_stated"]
    assert "C" not in {r["geneID"] for r in s1}


def test_self_check_r_scenario():
    long_rows, corum, annot = build_self_check_tables()
    res = run_complex_outlier_scores(long_rows, corum, annot, modality="protein")
    cx = { (r["SAMPLE_ID"], r["COMPLEX"]): r for r in res["complex"] }
    s21 = cx[("S21", "CX1")]
    s22 = cx[("S22", "CX1")]
    assert s21.get("COMPLEX_Z_outlier") or abs(s21["COMPLEX_ZSCORE"]) >= 2
    assert not s21.get("PQR_outlier")
    assert any(
        p["SAMPLE_ID"] == "S22" and ("A" in (p["gene_a"], p["gene_b"]))
        for p in res["pairs"]
    )
    assert abs(s22["COMPLEX_ZSCORE"]) < abs(s21["COMPLEX_ZSCORE"])
    assert s22["causal_member"] is True

    # scores invariant to causal labels
    annot2 = [{**a, "CATEGORY": None, "KNOWN_MUTATION": None} for a in annot]
    res2 = run_complex_outlier_scores(long_rows, corum, annot2, modality="protein")
    s22b = {(r["SAMPLE_ID"], r["COMPLEX"]): r for r in res2["complex"]}[("S22", "CX1")]
    assert s22["COMPLEX_ZSCORE"] == pytest.approx(s22b["COMPLEX_ZSCORE"], abs=1e-8)
    assert s22b["causal_member"] is False


def test_mitotyping_mitopps_and_rollup_taxonomy():
    assert pathway_parent_l2("Complex I subunits") == "Complex I"
    assert pathway_parent_l1("Complex I subunits") == "OxPhos"
    assert pathway_parent_l1("TCA cycle") == "Metabolism"
    hier = build_pathway_hierarchy(["Complex I subunits", "TCA cycle"])
    assert {h["parent_L1"] for h in hier} == {"OxPhos", "Metabolism"}

    # tiny mitoPPS closed form
    score = np.array([[1.0, 2.0, 1.5], [2.0, 2.0, 2.5], [1.0, 1.0, 1.0]], dtype=float)
    samples = ["C1", "C2", "P1"]
    Rref = reference_ratio_matrix(score, ["P", "Q", "R"], samples, ["C1", "C2"], center="median")
    pps, npu = calc_mitoPPS(score, Rref)
    assert pps.shape == (3, 3)
    assert np.all(npu[:, 0] >= 0)


def test_full_pipeline_writes_parquet_null_not_zero(tmp_path: Path):
    _, gene_rows = read_delimited_table(FIX / "complex_gene_scores.tsv")
    _, corum = read_delimited_table(FIX / "corum_membership.tsv")
    _, annot = read_delimited_table(FIX / "sample_annotation_complexes.tsv")
    _, mito = read_delimited_table(FIX / "mito_groups.tsv")
    _, g2p = read_delimited_table(FIX / "gene_to_pathway.tsv")

    # inject an unobserved numeric as empty → None
    for r in gene_rows:
        if r["SAMPLE_ID"] == "S01" and r["geneID"] == "D":
            r["PROTEIN_LOG2FC"] = None
            r["PROTEIN_ZSCORE"] = None
            r["PROTEIN_PVALUE"] = None

    result = run_full_complexes_pipeline(
        long_rows=gene_rows,
        corum=corum,
        mito_groups=mito,
        gene_to_pathway=g2p,
        annot=annot,
        control_samples=[f"S{i:02d}" for i in range(1, 21)],
        modality="protein",
    )
    assert any(r["row_kind"] == "complex" for r in result["evidence"])
    assert any(r["row_kind"] == "mitotype_pathway" for r in result["evidence"])
    assert any(r["row_kind"] == "mitotype_rollup_L2" for r in result["evidence"])
    assert any(r["row_kind"] == "mitotype_rollup_L1" for r in result["evidence"])
    assert any(r.get("source") == "MitoCarta" for r in result["complex"])

    for r in result["evidence"]:
        for k in ("complex_z", "complex_padj", "abs_Z", "rel_Z", "mitoPPS"):
            v = r.get(k)
            assert v is None or isinstance(v, (int, float))
            assert not (isinstance(v, float) and math.isnan(v))

    out = write_evidence_complex_parquet(
        result["evidence"], tmp_path / "evidence_complex.parquet", members=result["members"]
    )
    assert out.is_file()
    assert out.with_name("evidence_complex_members.parquet").is_file()
    table = pq.read_table(out)
    assert table.num_rows == len(result["evidence"])
    # provenance columns present
    names = set(table.column_names)
    assert {"method", "version", "release", "exclusion_stated", "n_excluded"} <= names


def test_parse_float_null_on_fixture():
    assert parse_float_or_null("") is None
    assert parse_float_or_null("NA") is None
