"""Synthetic tables mirroring R ``.self_check_complex_outlier_scores`` (seed=1)."""

from __future__ import annotations

from typing import Any

import numpy as np


def build_self_check_tables() -> tuple[
    list[dict[str, Any]], list[dict[str, Any]], list[dict[str, Any]]
]:
    rng = np.random.default_rng(1)
    genes = ["A", "B", "C", "D"]
    samples = [f"S{i:02d}" for i in range(1, 23)]
    corum = [
        {"geneID": "A", "COMPLEX": "CX1", "N_subunits": 3},
        {"geneID": "B", "COMPLEX": "CX1", "N_subunits": 3},
        {"geneID": "C", "COMPLEX": "CX1", "N_subunits": 3},
        {"geneID": "A", "COMPLEX": "CX2", "N_subunits": 2},
        {"geneID": "B", "COMPLEX": "CX2", "N_subunits": 2},
    ]

    long_rows: list[dict[str, Any]] = []
    for sample in samples:
        for gene in genes:
            from scipy.stats import norm

            fc = float(rng.normal(0, 0.15))
            z = fc / 0.15
            p = float(2 * norm.cdf(-abs(z)))
            long_rows.append(
                {
                    "SAMPLE_ID": sample,
                    "geneID": gene,
                    "PROTEIN_LOG2FC": fc,
                    "PROTEIN_ZSCORE": z,
                    "PROTEIN_PVALUE": p,
                    "PROTEIN_outlier": abs(z) >= 3,
                }
            )

    def _set(sample: str, gene: str, fc: float, p: float) -> None:
        for r in long_rows:
            if r["SAMPLE_ID"] == sample and r["geneID"] == gene:
                r["PROTEIN_LOG2FC"] = fc
                r["PROTEIN_ZSCORE"] = fc / 0.15
                r["PROTEIN_PVALUE"] = p
                r["PROTEIN_outlier"] = True

    for g in ("A", "B", "C"):
        _set("S21", g, -2.0, 1e-6)
    _set("S22", "A", -2.5, 1e-8)

    annot = []
    for sample in samples:
        if sample == "S21":
            annot.append(
                {"SAMPLE_ID": sample, "CATEGORY": "I", "KNOWN_MUTATION": "A"}
            )
        elif sample == "S22":
            annot.append(
                {"SAMPLE_ID": sample, "CATEGORY": "I", "KNOWN_MUTATION": "A"}
            )
        else:
            annot.append(
                {"SAMPLE_ID": sample, "CATEGORY": None, "KNOWN_MUTATION": None}
            )
    return long_rows, corum, annot


def write_fixture_files(out_dir) -> dict[str, Any]:
    """Write TSV fixtures under ``pipelines/fixtures/synthetic/``."""
    from pathlib import Path

    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    long_rows, corum, annot = build_self_check_tables()

    # gene scores
    _write_tsv(
        out / "complex_gene_scores.tsv",
        long_rows,
        [
            "SAMPLE_ID",
            "geneID",
            "PROTEIN_LOG2FC",
            "PROTEIN_ZSCORE",
            "PROTEIN_PVALUE",
            "PROTEIN_outlier",
        ],
    )
    _write_tsv(
        out / "corum_membership.tsv",
        corum,
        ["geneID", "COMPLEX", "N_subunits"],
    )
    _write_tsv(
        out / "sample_annotation_complexes.tsv",
        [
            {
                "SAMPLE_ID": a["SAMPLE_ID"],
                "CATEGORY": a["CATEGORY"] or "",
                "KNOWN_MUTATION": a["KNOWN_MUTATION"] or "",
            }
            for a in annot
        ],
        ["SAMPLE_ID", "CATEGORY", "KNOWN_MUTATION"],
    )

    mito_groups = [
        {"geneID": "A", "COMPLEX": "Mito group OXPHOS-like", "N_subunits": 3},
        {"geneID": "B", "COMPLEX": "Mito group OXPHOS-like", "N_subunits": 3},
        {"geneID": "C", "COMPLEX": "Mito group OXPHOS-like", "N_subunits": 3},
        {"geneID": "A", "COMPLEX": "Mito group small", "N_subunits": 2},
        {"geneID": "D", "COMPLEX": "Mito group small", "N_subunits": 2},
    ]
    _write_tsv(
        out / "mito_groups.tsv",
        mito_groups,
        ["geneID", "COMPLEX", "N_subunits"],
    )

    g2p = [
        {"Gene": "A", "Pathway": "Complex I subunits"},
        {"Gene": "B", "Pathway": "Complex I subunits"},
        {"Gene": "C", "Pathway": "Complex I assembly factors"},
        {"Gene": "D", "Pathway": "Complex I assembly factors"},
        {"Gene": "A", "Pathway": "TCA cycle"},
        {"Gene": "B", "Pathway": "TCA cycle"},
        {"Gene": "C", "Pathway": "TCA cycle"},
        {"Gene": "D", "Pathway": "Fatty acid oxidation"},
        {"Gene": "A", "Pathway": "Fatty acid oxidation"},
    ]
    _write_tsv(out / "gene_to_pathway.tsv", g2p, ["Gene", "Pathway"])
    return {
        "gene_scores": out / "complex_gene_scores.tsv",
        "corum": out / "corum_membership.tsv",
        "annotation": out / "sample_annotation_complexes.tsv",
        "mito_groups": out / "mito_groups.tsv",
        "gene_to_pathway": out / "gene_to_pathway.tsv",
    }


def _write_tsv(path, rows: list[dict], cols: list[str]) -> None:
    lines = ["\t".join(cols)]
    for r in rows:
        cells = []
        for c in cols:
            v = r.get(c)
            if v is None:
                cells.append("")
            elif isinstance(v, bool):
                cells.append("TRUE" if v else "FALSE")
            else:
                cells.append(str(v))
        lines.append("\t".join(cells))
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
