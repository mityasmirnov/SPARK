"""Aberrant complex scores: abundance mean-z, AlteredPQR, Complexome.

Port of ``Scripts/MultiOmics/Proteomics/Protein_complexes/complex_outlier_scores.R``.
Deterministic given the same long table + CORUM membership.
"""

from __future__ import annotations

import itertools
import math
from typing import Any

import numpy as np
from scipy import stats

from ._nulls import parse_float_or_null, parse_optional_str

PQR_Z_THRESHOLD = 3.5
ABUNDANCE_Z_THRESHOLD = 3.0
ABUNDANCE_PADJ_THRESHOLD = 0.1
MODULE_ENDPOINT_CATEGORIES = frozenset({"I", "I.m", "IIa", "III"})

PROTEIN_COLS = {
    "value": "PROTEIN_LOG2FC",
    "z": "PROTEIN_ZSCORE",
    "p": "PROTEIN_PVALUE",
    "outlier": "PROTEIN_outlier",
}
RNA_COLS = {
    "value": "RNA_LOG2FC",
    "z": "RNA_ZSCORE",
    "p": "RNA_PVALUE",
    "outlier": "RNA_outlier",
}


def resolve_value_columns(modality: str = "protein") -> dict[str, str]:
    if modality == "protein":
        return dict(PROTEIN_COLS)
    if modality == "rna":
        return dict(RNA_COLS)
    raise ValueError(f"modality must be protein|rna, got {modality!r}")


def p_adjust_by(p_values: list[float | None]) -> list[float | None]:
    """Benjamini–Yekutieli FDR (R ``p.adjust(..., method='BY')``)."""
    n = len(p_values)
    out: list[float | None] = [None] * n
    indexed = [(i, p) for i, p in enumerate(p_values) if p is not None and math.isfinite(p)]
    if not indexed:
        return out
    m = len(indexed)
    indexed.sort(key=lambda t: t[1])
    harmonic = sum(1.0 / k for k in range(1, m + 1))
    # q_i = min_{k>=i} (m * H_m * p_(k) / k), capped at 1 (monotone from the right)
    raw = [
        (orig_i, min(1.0, m * harmonic * p / (rank0 + 1)))
        for rank0, (orig_i, p) in enumerate(indexed)
    ]
    running = 1.0
    for orig_i, q in reversed(raw):
        running = min(running, q)
        out[orig_i] = running
    return out


def _finite(x: float | None) -> bool:
    return x is not None and math.isfinite(x)


def filter_complex_membership(
    long_rows: list[dict[str, Any]],
    corum: list[dict[str, Any]],
    value_col: str,
) -> list[dict[str, Any]]:
    """Keep complexes with ≥2 quantified subunits and ≥ half of annotated subunits.

    Unobserved (non-finite) members are excluded from the statistic; each kept
    row records ``n_excluded`` for the complex×sample.
    """
    by_gene: dict[str, list[dict[str, Any]]] = {}
    for row in long_rows:
        gene = parse_optional_str(row.get("geneID") or row.get("gene_id"))
        sample = parse_optional_str(row.get("SAMPLE_ID") or row.get("sample_id"))
        if gene is None or sample is None:
            continue
        gene = gene.upper()
        val = parse_float_or_null(row.get(value_col))
        if not _finite(val):
            continue
        by_gene.setdefault(gene, []).append(
            {"SAMPLE_ID": sample, "geneID": gene, "value": float(val), "raw": row}
        )

    # complex → members
    complexes: dict[str, dict[str, Any]] = {}
    for c in corum:
        gene = parse_optional_str(c.get("geneID") or c.get("gene_id"))
        cx = parse_optional_str(c.get("COMPLEX") or c.get("complex"))
        if gene is None or cx is None:
            continue
        gene = gene.upper()
        n_ann = c.get("N_subunits")
        n_ann_f = parse_float_or_null(n_ann)
        entry = complexes.setdefault(cx, {"genes": set(), "n_subunits": None})
        entry["genes"].add(gene)
        if n_ann_f is not None:
            entry["n_subunits"] = int(n_ann_f)

    pc: list[dict[str, Any]] = []
    for cx, meta in complexes.items():
        genes = sorted(meta["genes"])
        n_subunits = meta["n_subunits"] if meta["n_subunits"] is not None else len(genes)
        # sample → quantified genes
        sample_genes: dict[str, list[dict[str, Any]]] = {}
        for g in genes:
            for hit in by_gene.get(g, []):
                sample_genes.setdefault(hit["SAMPLE_ID"], []).append(hit)
        for sample, hits in sample_genes.items():
            # unique by gene
            seen: dict[str, dict[str, Any]] = {}
            for h in hits:
                seen[h["geneID"]] = h
            n_quant = len(seen)
            n_excluded = n_subunits - n_quant
            if n_quant < 2 or n_quant < n_subunits / 2:
                continue
            for g, h in seen.items():
                pc.append(
                    {
                        "SAMPLE_ID": sample,
                        "COMPLEX": cx,
                        "geneID": g,
                        "value": h["value"],
                        "N_subunits": n_subunits,
                        "N_quantified_subunits": n_quant,
                        "n_excluded": n_excluded,
                        "exclusion_stated": (
                            f"{n_excluded} of {n_subunits} annotated subunits "
                            f"unobserved/excluded from statistic"
                            if n_excluded > 0
                            else "all annotated subunits quantified"
                        ),
                        "raw": h["raw"],
                    }
                )
    return pc


def score_abundance(pc: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """Mean-log2FC abundance arm (matches AE_complexes_* / score_abundance)."""
    # sample×complex mean
    means: dict[tuple[str, str], dict[str, Any]] = {}
    for row in pc:
        key = (row["SAMPLE_ID"], row["COMPLEX"])
        bucket = means.setdefault(
            key,
            {
                "values": [],
                "N_subunits": row["N_subunits"],
                "N_quantified_subunits": row["N_quantified_subunits"],
                "n_excluded": row["n_excluded"],
                "exclusion_stated": row["exclusion_stated"],
            },
        )
        bucket["values"].append(row["value"])

    # per complex, fit normal across samples' means
    by_complex: dict[str, list[tuple[str, float]]] = {}
    for (sample, cx), bucket in means.items():
        m = float(np.mean(bucket["values"]))
        by_complex.setdefault(cx, []).append((sample, m))

    fit: dict[str, tuple[float, float]] = {}
    for cx, pairs in by_complex.items():
        xs = [v for _, v in pairs if math.isfinite(v)]
        if len(xs) < 3:
            fit[cx] = (float("nan"), float("nan"))
        else:
            mu, sigma = stats.norm.fit(xs)
            fit[cx] = (float(mu), float(sigma) if sigma > 0 else float("nan"))

    rows: list[dict[str, Any]] = []
    # collect p for BY per sample
    staged: list[dict[str, Any]] = []
    for (sample, cx), bucket in means.items():
        mean_fc = float(np.mean(bucket["values"]))
        mu, sigma = fit[cx]
        if not math.isfinite(mu) or not math.isfinite(sigma) or sigma <= 0:
            staged.append(
                {
                    "SAMPLE_ID": sample,
                    "COMPLEX": cx,
                    "N_subunits": bucket["N_subunits"],
                    "N_quantified_subunits": bucket["N_quantified_subunits"],
                    "n_excluded": bucket["n_excluded"],
                    "exclusion_stated": bucket["exclusion_stated"],
                    "COMPLEX_LOG2FC": None,
                    "COMPLEX_ZSCORE": None,
                    "COMPLEX_FC": None,
                    "COMPLEX_PVALUE": None,
                    "mean_COMPLEX_LOG2FC": mean_fc,
                }
            )
            continue
        log2fc = mean_fc - mu
        z = log2fc / sigma
        p_one = stats.norm.cdf(mean_fc, loc=mu, scale=sigma)
        p_two = 2 * min(p_one, 1 - p_one)
        staged.append(
            {
                "SAMPLE_ID": sample,
                "COMPLEX": cx,
                "N_subunits": bucket["N_subunits"],
                "N_quantified_subunits": bucket["N_quantified_subunits"],
                "n_excluded": bucket["n_excluded"],
                "exclusion_stated": bucket["exclusion_stated"],
                "COMPLEX_LOG2FC": log2fc,
                "COMPLEX_ZSCORE": z,
                "COMPLEX_FC": 2**log2fc,
                "COMPLEX_PVALUE": p_two,
                "mean_COMPLEX_LOG2FC": mean_fc,
            }
        )

    by_sample: dict[str, list[dict[str, Any]]] = {}
    for r in staged:
        by_sample.setdefault(r["SAMPLE_ID"], []).append(r)
    for sample, group in by_sample.items():
        padj = p_adjust_by([g["COMPLEX_PVALUE"] for g in group])
        for g, q in zip(group, padj):
            g["COMPLEX_PADJ"] = q
            g["COMPLEX_outlier"] = (
                q is not None and q < ABUNDANCE_PADJ_THRESHOLD
            )
            z = g["COMPLEX_ZSCORE"]
            g["COMPLEX_Z_outlier"] = (
                z is not None and math.isfinite(z) and abs(z) >= ABUNDANCE_Z_THRESHOLD
            )
            g.pop("mean_COMPLEX_LOG2FC", None)
            rows.append(g)
    return rows


def modified_z_loo(x: np.ndarray) -> np.ndarray:
    """Iglewicz–Hoaglin modified z with leave-one-sample-out median/MAD."""
    n = len(x)
    out = np.full(n, np.nan, dtype=float)
    ok = np.where(np.isfinite(x))[0]
    if len(ok) < 5:
        return out
    xv = x[ok]
    for j, idx in enumerate(ok):
        ref = np.delete(xv, j)
        med = float(np.median(ref))
        md = float(np.median(np.abs(ref - med)))
        if not math.isfinite(md) or md < 1e-12:
            out[idx] = 0.0 if abs(xv[j] - med) < 1e-12 else math.copysign(math.inf, xv[j] - med)
        else:
            out[idx] = 0.6745 * (xv[j] - med) / md
    return out


def modified_z_frozen_ref(x: np.ndarray, ref_idx: np.ndarray) -> np.ndarray:
    n = len(x)
    out = np.full(n, np.nan, dtype=float)
    ref_idx = ref_idx[(ref_idx >= 0) & (ref_idx < n)]
    ref_vals = x[ref_idx]
    ref_vals = ref_vals[np.isfinite(ref_vals)]
    if len(ref_vals) < 5:
        return out
    med = float(np.median(ref_vals))
    md = float(np.median(np.abs(ref_vals - med)))
    ok = np.where(np.isfinite(x))[0]
    if not math.isfinite(md) or md < 1e-12:
        for i in ok:
            out[i] = 0.0 if abs(x[i] - med) < 1e-12 else math.copysign(math.inf, x[i] - med)
        return out
    out[ok] = 0.6745 * (x[ok] - med) / md
    return out


def _corum_pairs(pc: list[dict[str, Any]]) -> list[dict[str, str]]:
    by_cx: dict[str, set[str]] = {}
    for row in pc:
        by_cx.setdefault(row["COMPLEX"], set()).add(row["geneID"])
    pairs: list[dict[str, str]] = []
    for cx, genes in by_cx.items():
        g = sorted(genes)
        if len(g) < 2:
            continue
        for a, b in itertools.combinations(g, 2):
            pairs.append({"COMPLEX": cx, "gene_a": a, "gene_b": b})
    return pairs


def score_pqr(
    pc: list[dict[str, Any]],
    gene_z: dict[tuple[str, str], float | None],
    *,
    z_threshold: float = PQR_Z_THRESHOLD,
    ref_sample_ids: list[str] | None = None,
) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    """Per-sample AlteredPQR pair-ratio outliers and complex rollup."""
    pairs = _corum_pairs(pc)
    if not pairs:
        return [], []

    vals: dict[tuple[str, str], float] = {}
    for row in pc:
        vals[(row["SAMPLE_ID"], row["geneID"])] = row["value"]

    # expand pairs × samples
    samples = sorted({r["SAMPLE_ID"] for r in pc})
    ab_rows: list[dict[str, Any]] = []
    for pair in pairs:
        deltas: list[float] = []
        sample_order: list[str] = []
        for sample in samples:
            va = vals.get((sample, pair["gene_a"]))
            vb = vals.get((sample, pair["gene_b"]))
            if not _finite(va) or not _finite(vb):
                continue
            sample_order.append(sample)
            deltas.append(float(va) - float(vb))
        if len(deltas) < 5:
            continue
        arr = np.asarray(deltas, dtype=float)
        if ref_sample_ids:
            ref_set = set(ref_sample_ids)
            ref_i = np.array(
                [i for i, s in enumerate(sample_order) if s in ref_set], dtype=int
            )
            z = modified_z_frozen_ref(arr, ref_i)
            null_kind = "frozen_ref"
        else:
            z = modified_z_loo(arr)
            null_kind = "loo"
        for i, sample in enumerate(sample_order):
            gz_a = gene_z.get((sample, pair["gene_a"]))
            gz_b = gene_z.get((sample, pair["gene_b"]))
            ab_rows.append(
                {
                    "SAMPLE_ID": sample,
                    "COMPLEX": pair["COMPLEX"],
                    "gene_a": pair["gene_a"],
                    "gene_b": pair["gene_b"],
                    "delta": float(arr[i]),
                    "PQR_Z": float(z[i]) if math.isfinite(z[i]) else None,
                    "PQR_null": null_kind,
                    "gene_z_a": gz_a,
                    "gene_z_b": gz_b,
                    "PQR_outlier": bool(
                        math.isfinite(z[i]) and abs(z[i]) >= z_threshold
                    ),
                }
            )

    # frac samples per pair
    pair_keys: dict[tuple[str, str, str], list[bool]] = {}
    for r in ab_rows:
        key = (r["COMPLEX"], r["gene_a"], r["gene_b"])
        pair_keys.setdefault(key, []).append(r["PQR_outlier"])
    frac = {k: (sum(v) / len(v) if v else 0.0) for k, v in pair_keys.items()}
    for r in ab_rows:
        r["PQR_frac_samples"] = frac[(r["COMPLEX"], r["gene_a"], r["gene_b"])]

    pair_out = [
        {
            "SAMPLE_ID": r["SAMPLE_ID"],
            "COMPLEX": r["COMPLEX"],
            "gene_a": r["gene_a"],
            "gene_b": r["gene_b"],
            "delta": r["delta"],
            "PQR_Z": r["PQR_Z"],
            "PQR_frac_samples": r["PQR_frac_samples"],
            "gene_z_a": r["gene_z_a"],
            "gene_z_b": r["gene_z_b"],
        }
        for r in ab_rows
        if r["PQR_outlier"]
    ]

    # complex rollup
    cover = {
        (r["SAMPLE_ID"], r["COMPLEX"]): (
            r["N_subunits"],
            r["N_quantified_subunits"],
            r["n_excluded"],
            r["exclusion_stated"],
        )
        for r in pc
    }
    groups: dict[tuple[str, str], list[dict[str, Any]]] = {}
    for r in ab_rows:
        groups.setdefault((r["SAMPLE_ID"], r["COMPLEX"]), []).append(r)

    roll: list[dict[str, Any]] = []
    for (sample, cx), grp in groups.items():
        n_pairs = len(grp)
        n_alt = sum(1 for g in grp if g["PQR_outlier"])
        abs_zs = [abs(g["PQR_Z"]) for g in grp if g["PQR_Z"] is not None]
        max_abs = max(abs_zs) if abs_zs else None
        # driver
        alt = [g for g in grp if g["PQR_outlier"]]
        driver = None
        driver_n = None
        if alt:
            from collections import Counter

            drivers = []
            for g in alt:
                za = abs(g["gene_z_a"]) if g["gene_z_a"] is not None else -1.0
                zb = abs(g["gene_z_b"]) if g["gene_z_b"] is not None else -1.0
                drivers.append(g["gene_a"] if za >= zb else g["gene_b"])
            counts = Counter(drivers)
            n_alt_i = len(alt)
            keep = [d for d, c in counts.items() if c >= math.ceil(n_alt_i / 2)]
            if not keep:
                keep = [counts.most_common(1)[0][0]]
            driver = keep[0]
            driver_n = counts[driver]
        n_sub, n_quant, n_excl, excl = cover.get(
            (sample, cx), (None, None, None, None)
        )
        roll.append(
            {
                "SAMPLE_ID": sample,
                "COMPLEX": cx,
                "n_pairs": n_pairs,
                "n_altered_pairs": n_alt,
                "PQR_max_abs_z": max_abs,
                "PQR_frac_pairs_altered": n_alt / n_pairs if n_pairs else None,
                "PQR_outlier": n_alt >= 1,
                "PQR_driver": driver,
                "PQR_driver_n_pairs": driver_n,
                "N_subunits": n_sub,
                "N_quantified_subunits": n_quant,
                "n_excluded": n_excl,
                "exclusion_stated": excl,
            }
        )
    return pair_out, roll


def score_complexome(
    pc: list[dict[str, Any]],
    long_rows: list[dict[str, Any]],
    cols: dict[str, str],
) -> list[dict[str, Any]]:
    """Complexome-style score from gene-level outliers."""
    extra: dict[tuple[str, str], dict[str, Any]] = {}
    for row in long_rows:
        gene = parse_optional_str(row.get("geneID") or row.get("gene_id"))
        sample = parse_optional_str(row.get("SAMPLE_ID") or row.get("sample_id"))
        if gene is None or sample is None:
            continue
        gene = gene.upper()
        z = parse_float_or_null(row.get(cols["z"]))
        p = parse_float_or_null(row.get(cols["p"]))
        outlier = row.get(cols["outlier"])
        if isinstance(outlier, str):
            outlier = outlier.strip().lower() in {"true", "1", "t", "yes"}
        gene_call = bool(outlier) or (
            z is not None and math.isfinite(z) and abs(z) >= ABUNDANCE_Z_THRESHOLD
        )
        extra[(sample, gene)] = {"gene_z": z, "gene_p": p, "gene_call": gene_call}

    groups: dict[tuple[str, str], list[dict[str, Any]]] = {}
    for row in pc:
        groups.setdefault((row["SAMPLE_ID"], row["COMPLEX"]), []).append(row)

    out: list[dict[str, Any]] = []
    for (sample, cx), members in groups.items():
        terms = []
        n_out = 0
        vals = []
        for m in members:
            e = extra.get((sample, m["geneID"]), {})
            if e.get("gene_call"):
                n_out += 1
            p = e.get("gene_p")
            if p is None or not math.isfinite(p):
                p = np.finfo(float).tiny
            term = abs(m["value"]) * -math.log10(max(p, np.finfo(float).tiny))
            if not math.isfinite(term):
                term = 0.0
            terms.append(term)
            if math.isfinite(m["value"]):
                vals.append(m["value"])
        if not vals:
            direction = "indeterminate"
        elif all(v < 0 for v in vals):
            direction = "depletion"
        elif all(v > 0 for v in vals):
            direction = "enrichment"
        else:
            direction = "altered"
        n_meas = len(members)
        out.append(
            {
                "SAMPLE_ID": sample,
                "COMPLEX": cx,
                "N_subunits": members[0]["N_subunits"],
                "N_quantified_subunits": members[0]["N_quantified_subunits"],
                "n_excluded": members[0]["n_excluded"],
                "exclusion_stated": members[0]["exclusion_stated"],
                "coverage": members[0]["N_quantified_subunits"] / members[0]["N_subunits"],
                "n_gene_outliers": n_out,
                "COMPLEXOME_SCORE": sum(terms) / n_meas if n_meas else None,
                "COMPLEXOME_direction": direction,
                "COMPLEXOME_outlier": n_out >= 1,
            }
        )
    return out


def add_causal_priority(
    complex_rows: list[dict[str, Any]],
    corum: list[dict[str, Any]],
    annot: list[dict[str, Any]],
) -> list[dict[str, Any]]:
    """Flag causal membership for reporting priority only (scores unchanged)."""
    gene_complex: dict[str, set[str]] = {}
    for c in corum:
        gene = parse_optional_str(c.get("geneID") or c.get("gene_id"))
        cx = parse_optional_str(c.get("COMPLEX") or c.get("complex"))
        if gene and cx:
            gene_complex.setdefault(gene.upper(), set()).add(cx)

    ann_by: dict[str, dict[str, Any]] = {}
    for a in annot:
        sid = parse_optional_str(a.get("SAMPLE_ID") or a.get("sample_id"))
        if sid is None:
            continue
        mut = parse_optional_str(a.get("KNOWN_MUTATION"))
        cat = parse_optional_str(a.get("CATEGORY"))
        mut_u = mut.upper() if mut else None
        diagnosed = (
            cat in MODULE_ENDPOINT_CATEGORIES
            and mut_u is not None
            and mut_u not in {"CONTROL", "NA", "NONE"}
        )
        ann_by[sid] = {
            "KNOWN_MUTATION": mut_u,
            "CATEGORY": cat,
            "diagnosed": diagnosed,
        }

    out = []
    for r in complex_rows:
        row = dict(r)
        a = ann_by.get(row["SAMPLE_ID"], {})
        mut = a.get("KNOWN_MUTATION")
        causal = bool(
            a.get("diagnosed")
            and mut
            and row["COMPLEX"] in gene_complex.get(mut, set())
        )
        row["KNOWN_MUTATION"] = mut
        row["CATEGORY"] = a.get("CATEGORY")
        row["diagnosed"] = bool(a.get("diagnosed"))
        row["causal_member"] = causal
        out.append(row)

    score_cols = {
        "abundance": "COMPLEX_ZSCORE",
        "pqr": "PQR_max_abs_z",
        "complexome": "COMPLEXOME_SCORE",
    }
    by_sample: dict[str, list[dict[str, Any]]] = {}
    for r in out:
        by_sample.setdefault(r["SAMPLE_ID"], []).append(r)

    for sample, group in by_sample.items():
        for nm, sc in score_cols.items():
            if not any(sc in g for g in group):
                continue

            def _abs(g: dict[str, Any], col: str = sc) -> float:
                v = g.get(col)
                return abs(v) if v is not None and math.isfinite(v) else float("-inf")

            order_score = sorted(range(len(group)), key=lambda i: _abs(group[i]), reverse=True)
            for rank, i in enumerate(order_score, start=1):
                group[i][f"score_rank_{nm}"] = rank
            order_pri = sorted(
                range(len(group)),
                key=lambda i: (group[i].get("causal_member", False), _abs(group[i])),
                reverse=True,
            )
            for rank, i in enumerate(order_pri, start=1):
                group[i][f"priority_rank_{nm}"] = rank
        for g in group:
            g["priority_rank"] = (
                g.get("priority_rank_pqr")
                or g.get("priority_rank_complexome")
                or g.get("priority_rank_abundance")
            )
    return out


def merge_complex_scores(
    abund: list[dict[str, Any]],
    pqr_complex: list[dict[str, Any]],
    complexome: list[dict[str, Any]],
) -> list[dict[str, Any]]:
    keys = ("SAMPLE_ID", "COMPLEX")
    index: dict[tuple[str, str], dict[str, Any]] = {}
    for r in abund:
        index[(r["SAMPLE_ID"], r["COMPLEX"])] = dict(r)
    for r in pqr_complex:
        key = (r["SAMPLE_ID"], r["COMPLEX"])
        index.setdefault(key, {"SAMPLE_ID": r["SAMPLE_ID"], "COMPLEX": r["COMPLEX"]}).update(
            {k: v for k, v in r.items() if k not in keys or k in r}
        )
    for r in complexome:
        key = (r["SAMPLE_ID"], r["COMPLEX"])
        index.setdefault(key, {"SAMPLE_ID": r["SAMPLE_ID"], "COMPLEX": r["COMPLEX"]}).update(r)
    return list(index.values())


def run_complex_outlier_scores(
    long_rows: list[dict[str, Any]],
    corum: list[dict[str, Any]],
    annot: list[dict[str, Any]],
    *,
    modality: str = "protein",
    source: str = "CORUM",
) -> dict[str, Any]:
    cols = resolve_value_columns(modality)
    # normalize gene IDs
    normed = []
    for row in long_rows:
        r = dict(row)
        g = parse_optional_str(r.get("geneID") or r.get("gene_id"))
        if g:
            r["geneID"] = g.upper()
        normed.append(r)

    pc = filter_complex_membership(normed, corum, cols["value"])
    if not pc:
        raise ValueError("No complexes pass coverage filters")

    abund = score_abundance(pc)
    gene_z: dict[tuple[str, str], float | None] = {}
    for row in normed:
        sid = parse_optional_str(row.get("SAMPLE_ID") or row.get("sample_id"))
        gid = parse_optional_str(row.get("geneID"))
        if sid and gid:
            gene_z[(sid, gid.upper())] = parse_float_or_null(row.get(cols["z"]))
    pairs, pqr_cx = score_pqr(pc, gene_z)
    cx = score_complexome(pc, normed, cols)
    merged = merge_complex_scores(abund, pqr_cx, cx)
    for r in merged:
        r["source"] = source
        r["modality"] = modality
    merged = add_causal_priority(merged, corum, annot)

    # member table with states
    members = _member_states(pc, normed, cols, source=source)
    return {"complex": merged, "pairs": pairs, "members": members, "pc": pc}


def _member_states(
    pc: list[dict[str, Any]],
    long_rows: list[dict[str, Any]],
    cols: dict[str, str],
    *,
    source: str,
) -> list[dict[str, Any]]:
    long_idx: dict[tuple[str, str], dict[str, Any]] = {}
    for row in long_rows:
        sid = parse_optional_str(row.get("SAMPLE_ID") or row.get("sample_id"))
        gid = parse_optional_str(row.get("geneID") or row.get("gene_id"))
        if sid and gid:
            long_idx[(sid, gid.upper())] = row

    # annotated members per complex from pc coverage + exclusions
    # Build from pc rows (quantified) — unobserved annotated genes not in pc
    out: list[dict[str, Any]] = []
    seen_cx_sample: dict[tuple[str, str], dict[str, Any]] = {}
    for row in pc:
        key = (row["SAMPLE_ID"], row["COMPLEX"])
        seen_cx_sample[key] = row
        lr = long_idx.get((row["SAMPLE_ID"], row["geneID"]), {})
        z = parse_float_or_null(lr.get(cols["z"]))
        p = parse_float_or_null(lr.get(cols["p"]))
        out.append(
            {
                "SAMPLE_ID": row["SAMPLE_ID"],
                "COMPLEX": row["COMPLEX"],
                "source": source,
                "geneID": row["geneID"],
                "measurement_state": "observed",
                "value": row["value"],
                "z": z,
                "p": p,
                "excluded_from_statistic": False,
                "exclusion_stated": row["exclusion_stated"],
                "n_excluded": row["n_excluded"],
                "N_subunits": row["N_subunits"],
                "N_quantified_subunits": row["N_quantified_subunits"],
            }
        )
    return out
