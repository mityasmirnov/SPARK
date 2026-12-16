"""Assemble and write ``evidence_complex.parquet`` (+ members sidecar)."""

from __future__ import annotations

import json
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import pyarrow as pa
import pyarrow.parquet as pq

from ._util import stamp_output
from . import METHOD, RELEASE, __version__
from .mitotyping import (
    long_table_to_matrix,
    rollup_pathway_hits,
    run_mitotyping_layers,
)
from .scores import run_complex_outlier_scores


def build_evidence_complex_rows(
    *,
    complex_rows: list[dict[str, Any]],
    mitotype_rows: list[dict[str, Any]],
    rollup_l2: list[dict[str, Any]],
    rollup_l1: list[dict[str, Any]],
    method: str = METHOD,
    version: str = __version__,
    release: str = RELEASE,
) -> list[dict[str, Any]]:
    """Flatten complex + mitotype + roll-up rows into one evidence table."""
    generated_at = datetime.now(timezone.utc).isoformat()
    out: list[dict[str, Any]] = []

    for r in complex_rows:
        out.append(
            {
                "row_kind": "complex",
                "SAMPLE_ID": r.get("SAMPLE_ID"),
                "complex_id": r.get("COMPLEX"),
                "complex_name": r.get("COMPLEX"),
                "source": r.get("source") or "CORUM",
                "modality": r.get("modality"),
                "complex_z": r.get("COMPLEX_ZSCORE"),
                "complex_padj": r.get("COMPLEX_PADJ"),
                "complex_pvalue": r.get("COMPLEX_PVALUE"),
                "complex_log2fc": r.get("COMPLEX_LOG2FC"),
                "abundance_outlier": r.get("COMPLEX_outlier"),
                "abundance_z_outlier": r.get("COMPLEX_Z_outlier"),
                "pqr_max_abs_z": r.get("PQR_max_abs_z"),
                "pqr_frac_pairs_altered": r.get("PQR_frac_pairs_altered"),
                "pqr_outlier": r.get("PQR_outlier"),
                "pqr_driver": r.get("PQR_driver"),
                "complexome_score": r.get("COMPLEXOME_SCORE"),
                "complexome_direction": r.get("COMPLEXOME_direction"),
                "complexome_outlier": r.get("COMPLEXOME_outlier"),
                "n_subunits": r.get("N_subunits"),
                "n_quantified": r.get("N_quantified_subunits"),
                "n_excluded": r.get("n_excluded"),
                "exclusion_stated": r.get("exclusion_stated"),
                "causal_member": r.get("causal_member"),
                "priority_rank": r.get("priority_rank"),
                "abs_Z": None,
                "rel_Z": None,
                "mitoPPS": None,
                "log2_mitoPPS": None,
                "rollup_level": None,
                "parent_L1": None,
                "parent_L2": None,
                "method": method,
                "version": version,
                "release": release,
                "generated_at": generated_at,
                "value_origin": "computed",
            }
        )

    for r in mitotype_rows:
        out.append(
            {
                "row_kind": "mitotype_pathway",
                "SAMPLE_ID": r.get("SAMPLE_ID"),
                "complex_id": r.get("Pathway"),
                "complex_name": r.get("Pathway"),
                "source": r.get("source") or "MitoCarta",
                "modality": r.get("modality"),
                "complex_z": r.get("abs_Z"),
                "complex_padj": None,
                "complex_pvalue": None,
                "complex_log2fc": None,
                "abundance_outlier": None,
                "abundance_z_outlier": None,
                "pqr_max_abs_z": None,
                "pqr_frac_pairs_altered": None,
                "pqr_outlier": None,
                "pqr_driver": None,
                "complexome_score": None,
                "complexome_direction": None,
                "complexome_outlier": None,
                "n_subunits": r.get("n_genes"),
                "n_quantified": r.get("n_measured"),
                "n_excluded": r.get("n_excluded"),
                "exclusion_stated": r.get("exclusion_stated"),
                "causal_member": None,
                "priority_rank": None,
                "abs_Z": r.get("abs_Z"),
                "rel_Z": r.get("rel_Z"),
                "mitoPPS": r.get("mitoPPS"),
                "log2_mitoPPS": r.get("log2_mitoPPS"),
                "rollup_level": "L3",
                "parent_L1": r.get("parent_L1"),
                "parent_L2": r.get("parent_L2"),
                "method": method,
                "version": version,
                "release": release,
                "generated_at": generated_at,
                "value_origin": "computed",
            }
        )

    for level, rows in (("L2", rollup_l2), ("L1", rollup_l1)):
        for r in rows:
            out.append(
                {
                    "row_kind": f"mitotype_rollup_{level}",
                    "SAMPLE_ID": r.get("SAMPLE_ID"),
                    "complex_id": r.get("Pathway"),
                    "complex_name": r.get("Pathway"),
                    "source": "MitoCarta",
                    "modality": r.get("modality"),
                    "complex_z": r.get("abs_Z"),
                    "complex_padj": None,
                    "complex_pvalue": None,
                    "complex_log2fc": None,
                    "abundance_outlier": None,
                    "abundance_z_outlier": None,
                    "pqr_max_abs_z": None,
                    "pqr_frac_pairs_altered": None,
                    "pqr_outlier": None,
                    "pqr_driver": None,
                    "complexome_score": None,
                    "complexome_direction": None,
                    "complexome_outlier": None,
                    "n_subunits": r.get("n_pathways"),
                    "n_quantified": r.get("n_pathways"),
                    "n_excluded": r.get("n_excluded"),
                    "exclusion_stated": r.get("exclusion_stated"),
                    "causal_member": None,
                    "priority_rank": None,
                    "abs_Z": r.get("abs_Z"),
                    "rel_Z": r.get("rel_Z"),
                    "mitoPPS": r.get("mitoPPS"),
                    "log2_mitoPPS": r.get("log2_mitoPPS"),
                    "rollup_level": level,
                    "parent_L1": r.get("parent_L1"),
                    "parent_L2": r.get("parent_L2"),
                    "method": method,
                    "version": version,
                    "release": release,
                    "generated_at": generated_at,
                    "value_origin": "computed",
                }
            )
    return out


MITOTYPE_EXPORT_COLUMNS: tuple[str, ...] = (
    "SAMPLE_ID",
    "Pathway",
    "abs_Z",
    "rel_Z",
    "mitoPPS",
    "log2_mitoPPS",
    "parent_L1",
    "parent_L2",
)


def flatten_mitotype_pathway_rows(
    evidence_rows: list[dict[str, Any]],
    *,
    sample_id_field: str = "auto",
) -> list[dict[str, Any]]:
    """Flatten ``row_kind=mitotype_pathway`` rows to legacy-shaped long TSV rows.

    ``sample_id_field``:
    - ``auto`` — prefer ``SAMPLE_ID_RAW`` (OM*) when present, else ``SAMPLE_ID``
    - ``SAMPLE_ID`` / ``SAMPLE_ID_RAW`` — force that column
    """
    out: list[dict[str, Any]] = []
    for r in evidence_rows:
        if r.get("row_kind") != "mitotype_pathway":
            continue
        if sample_id_field == "auto":
            sid = r.get("SAMPLE_ID_RAW") or r.get("SAMPLE_ID")
        else:
            sid = r.get(sample_id_field)
        pathway = r.get("complex_id") or r.get("complex_name") or r.get("Pathway")
        out.append(
            {
                "SAMPLE_ID": sid,
                "Pathway": pathway,
                "abs_Z": r.get("abs_Z"),
                "rel_Z": r.get("rel_Z"),
                "mitoPPS": r.get("mitoPPS"),
                "log2_mitoPPS": r.get("log2_mitoPPS"),
                "parent_L1": r.get("parent_L1"),
                "parent_L2": r.get("parent_L2"),
            }
        )
    return out


def write_mitotype_tsv(
    rows: list[dict[str, Any]],
    out_path: Path | str,
    *,
    columns: tuple[str, ...] = MITOTYPE_EXPORT_COLUMNS,
) -> Path:
    """Write mitotype long TSV for Y7 parity (never commit patient tables)."""
    out = Path(out_path)
    out.parent.mkdir(parents=True, exist_ok=True)

    def _cell(v: Any) -> str:
        if v is None:
            return ""
        if isinstance(v, float):
            return f"{v:.10g}"
        return str(v)

    lines = ["\t".join(columns)]
    for r in rows:
        lines.append("\t".join(_cell(r.get(c)) for c in columns))
    out.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return out


def export_mitotypes_from_evidence_parquet(
    evidence_path: Path | str,
    out_path: Path | str,
    *,
    sample_id_field: str = "auto",
) -> dict[str, Any]:
    """Read ``evidence_complex.parquet`` and write pathway mitotype TSV."""
    path = Path(evidence_path)
    table = pq.read_table(path)
    rows = table.to_pylist()
    flat = flatten_mitotype_pathway_rows(rows, sample_id_field=sample_id_field)
    written = write_mitotype_tsv(flat, out_path)
    return {
        "evidence_complex": str(path),
        "out": str(written),
        "n_mitotype_rows": len(flat),
        "sample_id_field": sample_id_field,
    }


def write_evidence_complex_parquet(
    rows: list[dict[str, Any]],
    out_path: Path | str,
    *,
    members: list[dict[str, Any]] | None = None,
    genome_build: str = "GRCh38",
    annotation_release: str = "GENCODE_v50",
    cohort_tags: list[str] | None = None,
    run_id: str = "complexes",
    method: str | None = None,
) -> Path:
    method_tag = method or METHOD
    out = Path(out_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    table = pa.Table.from_pylist(rows)
    pq.write_table(table, out)
    if members is not None:
        mem_path = out.with_name(out.stem + "_members.parquet")
        # strip non-serializable
        clean = [{k: v for k, v in m.items() if k != "raw"} for m in members]
        pq.write_table(pa.Table.from_pylist(clean), mem_path)
        stamp_output(
            mem_path,
            method=method_tag,
            release_id=RELEASE,
            run_id=run_id,
            genome_build=genome_build,
            annotation_release=annotation_release,
            cohort_tags=cohort_tags,
            version=__version__,
        )
    meta = out.with_suffix(".meta.json")
    meta.write_text(
        json.dumps(
            {
                "n_rows": len(rows),
                "method": method_tag,
                "version": __version__,
                "release": RELEASE,
                "path": str(out),
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )
    stamp_output(
        out,
        method=method_tag,
        release_id=RELEASE,
        run_id=run_id,
        genome_build=genome_build,
        annotation_release=annotation_release,
        cohort_tags=cohort_tags,
        version=__version__,
    )
    return out


def run_full_complexes_pipeline(
    *,
    long_rows: list[dict[str, Any]],
    corum: list[dict[str, Any]],
    mito_groups: list[dict[str, Any]] | None,
    gene_to_pathway: list[dict[str, Any]],
    annot: list[dict[str, Any]],
    control_samples: list[str],
    modality: str = "protein",
    value_col_linear: str | None = None,
    method: str | None = None,
    reference_mode: str = "twopass",
    min_genes: int = 3,
) -> dict[str, Any]:
    """Run CORUM complexes + optional mito groups + mitotyping roll-ups."""
    method_tag = method or METHOD
    corum_res = run_complex_outlier_scores(
        long_rows, corum, annot, modality=modality, source="CORUM"
    )
    complex_rows = list(corum_res["complex"])
    members = list(corum_res["members"])

    if mito_groups:
        mito_res = run_complex_outlier_scores(
            long_rows, mito_groups, annot, modality=modality, source="MitoCarta"
        )
        complex_rows.extend(mito_res["complex"])
        members.extend(mito_res["members"])

    # linear abundance for mitotyping: prefer intensity; else 2^log2FC
    cols_value = "PROTEIN_LOG2FC" if modality == "protein" else "RNA_LOG2FC"
    if value_col_linear and any(value_col_linear in r for r in long_rows):
        linear_rows = []
        for r in long_rows:
            nr = dict(r)
            # already linear
            linear_rows.append(nr)
        mat, genes, samples = long_table_to_matrix(linear_rows, value_col=value_col_linear)
    else:
        # convert log2FC to relative linear
        linear_rows = []
        for r in long_rows:
            nr = dict(r)
            from ._nulls import parse_float_or_null

            v = parse_float_or_null(r.get(cols_value))
            nr["_linear"] = (2.0**v) if v is not None else None
            linear_rows.append(nr)
        mat, genes, samples = long_table_to_matrix(linear_rows, value_col="_linear")

    ctrls = [s for s in control_samples if s in samples]
    if len(ctrls) < 2:
        # Cohort-internal: CowRD has almost no true unaffected controls.
        ctrls = list(samples)

    mito_tidy = run_mitotyping_layers(
        mat,
        genes,
        samples,
        gene_to_pathway,
        ctrls,
        modality=modality,
        min_genes=min_genes,
        reference_mode=reference_mode,
    )
    roll_l2 = rollup_pathway_hits(mito_tidy, level="L2")
    roll_l1 = rollup_pathway_hits(mito_tidy, level="L1")

    evidence = build_evidence_complex_rows(
        complex_rows=complex_rows,
        mitotype_rows=mito_tidy,
        rollup_l2=roll_l2,
        rollup_l1=roll_l1,
        method=method_tag,
    )
    return {
        "evidence": evidence,
        "complex": complex_rows,
        "members": members,
        "pairs": corum_res["pairs"],
        "mitotype": mito_tidy,
        "rollup_l2": roll_l2,
        "rollup_l1": roll_l1,
        "method": method_tag,
    }
