"""Mitotyping absolute / relative layers and L1/L2 roll-ups.

Ports ``src/mitotyping/mitotyping_core.R`` / ``mitotyping_rollup.R`` for
``evidence_complex.parquet``. Robust Z matches R (LOO controls, scale floor,
uncalibrated→NA). Scaled-t padj on relative Z when ≥8 controls.
"""

from __future__ import annotations

import math
import re
from typing import Any

import numpy as np

from ._nulls import parse_float_or_null, parse_optional_str

PATHWAY_L1_RULES: dict[str, tuple[str, ...]] = {
    "OxPhos": (
        r"^Complex [IVX]+",
        r"^C(I|II|III|IV|V) (subunits|assembly)",
        r"^Respirasome",
        r"^Coenzyme Q",
        r"^Cytochrome c",
        r"^ATP synthase",
        r"^OXPHOS",
        r"^OxPhos",
    ),
    "Mitochondrial central dogma": (
        r"^mtDNA",
        r"^mtRNA",
        r"^Transcription$",
        r"^Translation",
        r"^Mitochondrial ribosome",
        r"^fMet",
        r"^Polycistronic",
        r"^mt-tRNA",
        r"^mt-rRNA",
        r"^mt-mRNA",
    ),
    "Metabolism": (
        r"^TCA",
        r"^Fatty acid",
        r"^Amino acid",
        r"^Serine",
        r"^Glycolysis",
        r"^Pentose",
        r"^Urea",
        r"^Propanoate",
        r"^One carbon",
        r"^Folate",
        r"^Glutamine",
        r"^Branched-chain",
        r"^Ketone",
        r"^Gluconeogenesis",
        r"metabolism$",
        r"^Metals and cofactors",
    ),
    "Protein homeostasis": (
        r"^Protein import",
        r"^TOM",
        r"^TIM",
        r"^SAM$",
        r"^MIA40",
        r"^Mitophagy",
        r"^Fission",
        r"^Fusion",
        r"^Protease",
        r"^UPR",
    ),
}

_L2_SUFFIX = re.compile(
    r" (subunits|assembly factors|assembly|biogenesis|processing|import|"
    r"stability and decay)$",
    re.IGNORECASE,
)


def pathway_parent_l2(pathway: str) -> str:
    return _L2_SUFFIX.sub("", pathway)


def pathway_parent_l1(pathway: str) -> str:
    for grp, patterns in PATHWAY_L1_RULES.items():
        for pat in patterns:
            if re.search(pat, pathway, flags=re.IGNORECASE):
                return grp
    return "Other"


def build_pathway_hierarchy(pathways: list[str]) -> list[dict[str, str]]:
    rows = []
    for p in sorted(set(pathways)):
        rows.append(
            {
                "Pathway": p,
                "parent_L2": pathway_parent_l2(p),
                "parent_L1": pathway_parent_l1(p),
            }
        )
    return rows


def mito_pathway_scores(
    expr: np.ndarray,
    gene_names: list[str],
    sample_names: list[str],
    gene_to_pathway: list[dict[str, Any]],
    *,
    min_genes: int = 3,
) -> dict[str, Any]:
    """Pathway mean linear abundance (genes × samples matrix)."""
    gene_index = {g.upper(): i for i, g in enumerate(gene_names)}
    path_genes: dict[str, list[int]] = {}
    for row in gene_to_pathway:
        gene = parse_optional_str(row.get("Gene") or row.get("gene") or row.get("geneID"))
        path = parse_optional_str(row.get("Pathway") or row.get("pathway"))
        if gene is None or path is None:
            continue
        gi = gene_index.get(gene.upper())
        if gi is None:
            continue
        path_genes.setdefault(path, []).append(gi)

    keep = {p: idxs for p, idxs in path_genes.items() if len(set(idxs)) >= min_genes}
    dropped = sorted(set(path_genes) - set(keep))
    paths = sorted(keep)
    score = np.full((len(paths), len(sample_names)), np.nan, dtype=float)
    n_measured = np.zeros_like(score)
    for pi, path in enumerate(paths):
        idxs = sorted(set(keep[path]))
        block = expr[idxs, :]
        for j in range(len(sample_names)):
            col = block[:, j]
            ok = np.isfinite(col)
            n = int(ok.sum())
            n_measured[pi, j] = n
            if n > 0:
                score[pi, j] = float(np.mean(col[ok]))
    return {
        "pathways": paths,
        "samples": list(sample_names),
        "score": score,
        "n_measured": n_measured,
        "n_genes": {p: len(set(keep[p])) for p in paths},
        "dropped_pathways": dropped,
    }


def reference_ratio_matrix(
    score: np.ndarray,
    pathways: list[str],
    sample_names: list[str],
    reference_samples: list[str],
    *,
    center: str = "median",
) -> np.ndarray:
    ref_idx = [sample_names.index(s) for s in reference_samples if s in sample_names]
    if len(ref_idx) < 2:
        raise ValueError("need ≥2 reference samples present in score matrix")
    S = score[:, ref_idx]
    p = score.shape[0]
    if center == "mean":
        acc = np.zeros((p, p), dtype=float)
        cnt = np.zeros((p, p), dtype=float)
        for j in range(S.shape[1]):
            v = S[:, j]
            with np.errstate(divide="ignore", invalid="ignore"):
                r = np.divide.outer(v, v)
            ok = np.isfinite(r)
            acc[ok] += r[ok]
            cnt[ok] += 1
        with np.errstate(divide="ignore", invalid="ignore"):
            Rref = acc / cnt
        Rref[cnt == 0] = np.nan
    else:
        cube = []
        for j in range(S.shape[1]):
            v = S[:, j]
            with np.errstate(divide="ignore", invalid="ignore"):
                cube.append(np.divide.outer(v, v))
        stacked = np.stack(cube, axis=0)
        Rref = np.nanmedian(stacked, axis=0)
    np.fill_diagonal(Rref, np.nan)
    Rref[~np.isfinite(Rref)] = np.nan
    return Rref


def calc_mitoPPS(score: np.ndarray, Rref: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Closed-form mitoPPS (relative layer)."""
    p, n = score.shape
    W = np.zeros_like(Rref)
    with np.errstate(divide="ignore", invalid="ignore"):
        W = 1.0 / Rref
    wok = np.isfinite(W)
    W = np.where(wok, W, 0.0)
    out = np.full((p, n), np.nan, dtype=float)
    npu = np.zeros((p, n), dtype=int)
    offdiag = ~np.eye(p, dtype=bool)
    for j in range(n):
        v = score[:, j]
        valid_q = np.isfinite(v) & (v > 0)
        inv = np.where(valid_q, 1.0 / v, 0.0)
        Wj = W.copy()
        Wj[:, ~valid_q] = 0.0
        np.fill_diagonal(Wj, 0.0)
        s = Wj @ inv * v
        n_used = (wok & offdiag & valid_q[np.newaxis, :]).sum(axis=1).astype(int)
        with np.errstate(divide="ignore", invalid="ignore"):
            res = s / n_used
        bad = (~np.isfinite(v)) | (v <= 0) | (n_used == 0)
        res[bad] = np.nan
        out[:, j] = res
        npu[:, j] = n_used
    return out, npu


def robust_z_vs_controls(
    mat: np.ndarray,
    sample_names: list[str],
    control_samples: list[str],
    *,
    min_scale_quantile: float = 0.05,
    min_controls: int = 5,
    return_meta: bool = False,
) -> np.ndarray | tuple[np.ndarray, dict[str, Any]]:
    """Robust Z vs controls with leave-one-out for control columns (R parity).

    Matches ``mitotyping_core.R::robust_z_vs_controls``:
    - test sample: (x - median(ctrl)) / (1.4826 * MAD(ctrl))
    - control sample: same with that control left out
    - scale floored at the ``min_scale_quantile`` of positive pathway scales
    - pathways with too few finite controls or non-positive MAD → NA (uncalibrated)
    """
    name_to_j = {s: j for j, s in enumerate(sample_names)}
    ctrl_idx = [name_to_j[s] for s in control_samples if s in name_to_j]
    p, n = mat.shape
    empty = np.full((p, n), np.nan, dtype=float)
    meta: dict[str, Any] = {
        "n_controls": len(ctrl_idx),
        "min_controls": min_controls,
        "scale_floor": None,
        "uncalibrated": np.ones(p, dtype=bool),
        "center": np.full(p, np.nan, dtype=float),
        "scale": np.full(p, np.nan, dtype=float),
    }
    if len(ctrl_idx) < min_controls:
        return (empty, meta) if return_meta else empty

    C = mat[:, ctrl_idx]
    n_ok = np.sum(np.isfinite(C), axis=1)
    with np.errstate(all="ignore"):
        med = np.nanmedian(C, axis=1)
        mad = np.nanmedian(np.abs(C - med[:, np.newaxis]), axis=1)
    scl = 1.4826 * mad
    pos = scl[np.isfinite(scl) & (scl > 0)]
    floor_val = float(np.quantile(pos, min_scale_quantile)) if len(pos) else float("nan")
    uncal = (~np.isfinite(scl)) | (scl <= 0) | (n_ok < min_controls)
    scale_used = np.where(uncal, np.nan, np.maximum(scl, floor_val))

    Z = np.full((p, n), np.nan, dtype=float)
    for j in range(n):
        col = mat[:, j]
        with np.errstate(divide="ignore", invalid="ignore"):
            Z[:, j] = (col - med) / scale_used

    # Leave-one-out recalibration for control columns
    if len(ctrl_idx) >= min_controls + 1:
        for s_idx in ctrl_idx:
            others = [k for k in ctrl_idx if k != s_idx]
            Cl = mat[:, others]
            with np.errstate(all="ignore"):
                m_l = np.nanmedian(Cl, axis=1)
                mad_l = np.nanmedian(np.abs(Cl - m_l[:, np.newaxis]), axis=1)
            s_l = 1.4826 * mad_l
            s_l = np.maximum(s_l, floor_val)
            with np.errstate(divide="ignore", invalid="ignore"):
                Z[:, s_idx] = (mat[:, s_idx] - m_l) / s_l

    Z[uncal, :] = np.nan
    meta.update(
        {
            "center": med,
            "scale": scl,
            "scale_used": scale_used,
            "uncalibrated": uncal,
            "scale_floor": floor_val,
        }
    )
    return (Z, meta) if return_meta else Z


def twopass_reference(
    score: np.ndarray,
    pathways: list[str],
    *,
    z_cut: float = 3.0,
    min_ref: int = 20,
    max_trim_frac: float = 0.30,
    min_scale_quantile: float = 0.05,
) -> dict[str, Any]:
    """Two-pass trimmed cohort-internal reference.

    Returns ``Rref`` plus centre/scale on the log score scale. For cohorts
    without unaffected controls.
    """
    p, s = score.shape
    if s < min_ref:
        raise ValueError(f"only {s} samples supplied but min_ref = {min_ref}")
    with np.errstate(divide="ignore", invalid="ignore"):
        L = np.log(score)
    L[~np.isfinite(L)] = np.nan

    c1 = np.nanmedian(L, axis=1)
    mad1 = np.nanmedian(np.abs(L - c1[:, np.newaxis]), axis=1)
    s1 = 1.4826 * mad1
    pos = s1[np.isfinite(s1) & (s1 > 0)]
    floor1 = float(np.quantile(pos, min_scale_quantile)) if len(pos) else float("nan")
    s1f = np.where(np.isfinite(s1), np.maximum(s1, floor1), floor1)
    with np.errstate(divide="ignore", invalid="ignore"):
        Z1 = (L - c1[:, np.newaxis]) / s1f[:, np.newaxis]
    flag = np.abs(Z1) > z_cut
    flag[~np.isfinite(Z1)] = False

    max_trim = int(min(math.floor(max_trim_frac * s), s - min_ref))
    max_trim = max(max_trim, 0)
    recurrent = np.zeros(p, dtype=bool)
    for i in range(p):
        n_f = int(flag[i].sum())
        if n_f > max_trim:
            recurrent[i] = True
            # R: keep the max_trim most extreme cells as trimmed (order by |Z|)
            abs_z = np.abs(Z1[i])
            abs_z[~np.isfinite(abs_z)] = -np.inf
            ord_idx = np.argsort(-abs_z)
            newflag = np.zeros(s, dtype=bool)
            newflag[ord_idx[:max_trim]] = True
            flag[i] = newflag

    W = (~flag) & np.isfinite(L)
    c2 = np.full(p, np.nan)
    s2 = np.full(p, np.nan)
    n_ref = np.zeros(p, dtype=int)
    for i in range(p):
        v = L[i, W[i]]
        n_ref[i] = int(v.size)
        if n_ref[i] >= 3:
            c2[i] = float(np.median(v))
            mad = float(np.median(np.abs(v - c2[i])))
            s2[i] = 1.4826 * mad
        else:
            c2[i] = c1[i]
            s2[i] = s1[i]
    pos2 = s2[np.isfinite(s2) & (s2 > 0)]
    floor2 = float(np.quantile(pos2, min_scale_quantile)) if len(pos2) else float("nan")
    s2f = np.where(np.isfinite(s2), np.maximum(s2, floor2), floor2)

    Lz = np.where(np.isfinite(L), L, 0.0)
    Wd = W.astype(float)
    n_pair = Wd @ Wd.T
    num = (Wd * Lz) @ Wd.T - Wd @ (Wd * Lz).T
    with np.errstate(divide="ignore", invalid="ignore"):
        Rref = np.exp(num / n_pair)
    Rref[~np.isfinite(Rref)] = np.nan
    np.fill_diagonal(Rref, np.nan)

    return {
        "centre": c2,
        "scale": s2f,
        "W": W,
        "Rref": Rref,
        "pathways": list(pathways),
        "n_reference": n_ref,
        "flagged": flag,
        "recurrent": recurrent,
        "params": {
            "z_cut": z_cut,
            "min_ref": min_ref,
            "max_trim_frac": max_trim_frac,
            "min_scale_quantile": min_scale_quantile,
            "n_samples": s,
            "reference_type": "two-pass trimmed cohort-internal",
        },
    }


def run_mitotyping_layers(
    expr: np.ndarray,
    gene_names: list[str],
    sample_names: list[str],
    gene_to_pathway: list[dict[str, Any]],
    control_samples: list[str],
    *,
    modality: str = "protein",
    min_genes: int = 3,
    reference_mode: str = "twopass",
) -> list[dict[str, Any]]:
    """Absolute + relative pathway scores with L1/L2 parents (tidy rows).

    ``reference_mode``:
    - ``twopass`` — default (trimmed cohort-internal ``Rref``; abs/rel Z
      still via ``robust_z_vs_controls`` on log2 layers, R parity).
    - ``single`` — ``Rref`` from control_samples only (median ratios).
    """
    sc = mito_pathway_scores(
        expr, gene_names, sample_names, gene_to_pathway, min_genes=min_genes
    )
    if not sc["pathways"]:
        return []
    if reference_mode == "twopass":
        min_ref = min(20, max(3, len(sc["samples"]) - 1))
        tp = twopass_reference(sc["score"], sc["pathways"], min_ref=min_ref)
        Rref = tp["Rref"]
    elif reference_mode == "single":
        Rref = reference_ratio_matrix(
            sc["score"], sc["pathways"], sc["samples"], control_samples, center="median"
        )
    else:
        raise ValueError(f"reference_mode must be twopass|single, got {reference_mode!r}")
    mito_pps, n_pairs = calc_mitoPPS(sc["score"], Rref)
    with np.errstate(divide="ignore", invalid="ignore"):
        log2_pps = np.log2(mito_pps)
        log2_score = np.log2(sc["score"])
        log2_score[~np.isfinite(log2_score)] = np.nan
    # R: abs_Z / rel_Z are robust Z of log2 layers vs control_samples (LOO).
    z_abs = robust_z_vs_controls(log2_score, sc["samples"], control_samples)
    z_rel = robust_z_vs_controls(log2_pps, sc["samples"], control_samples)
    hierarchy = {h["Pathway"]: h for h in build_pathway_hierarchy(sc["pathways"])}

    tidy: list[dict[str, Any]] = []
    for pi, path in enumerate(sc["pathways"]):
        h = hierarchy[path]
        for j, sample in enumerate(sc["samples"]):
            abs_z = z_abs[pi, j]
            rel_z = z_rel[pi, j]
            pps = mito_pps[pi, j]
            tidy.append(
                {
                    "SAMPLE_ID": sample,
                    "Pathway": path,
                    "parent_L2": h["parent_L2"],
                    "parent_L1": h["parent_L1"],
                    "modality": modality,
                    "source": "MitoCarta",
                    "abs_score": _nan_to_none(sc["score"][pi, j]),
                    "abs_Z": _nan_to_none(abs_z),
                    "rel_Z": _nan_to_none(rel_z),
                    "mitoPPS": _nan_to_none(pps),
                    "log2_mitoPPS": _nan_to_none(log2_pps[pi, j]),
                    "n_measured": int(sc["n_measured"][pi, j]),
                    "n_genes": sc["n_genes"][path],
                    "n_pairs_used": int(n_pairs[pi, j]),
                    "n_excluded": sc["n_genes"][path] - int(sc["n_measured"][pi, j]),
                    "exclusion_stated": (
                        f"{sc['n_genes'][path] - int(sc['n_measured'][pi, j])} of "
                        f"{sc['n_genes'][path]} pathway genes unobserved/excluded"
                        if sc["n_measured"][pi, j] < sc["n_genes"][path]
                        else "all pathway genes quantified"
                    ),
                }
            )
    ctrl = [s for s in control_samples if s in sc["samples"]]
    if len(ctrl) >= 8:
        from .scaled_t_null import calibrate_relative_z_table

        tidy, _cal_meta = calibrate_relative_z_table(tidy, ctrl, tail="left")
    return tidy


def rollup_pathway_hits(
    hits: list[dict[str, Any]],
    *,
    z_col: str = "rel_Z",
    level: str = "L2",
) -> list[dict[str, Any]]:
    """Worst ``z_col`` per L2 or L1 parent (matches mitotyping_rollup.R)."""
    if not hits:
        return []
    key_parent = "parent_L2" if level == "L2" else "parent_L1"
    groups: dict[tuple, list[dict[str, Any]]] = {}
    for h in hits:
        parent = h.get(key_parent) or h.get("Pathway")
        key = (h["SAMPLE_ID"], parent, h.get("parent_L1"), h.get("modality"))
        groups.setdefault(key, []).append(h)

    out: list[dict[str, Any]] = []
    for (sample, parent, l1, modality), grp in groups.items():
        def _z(r: dict[str, Any]) -> float:
            v = r.get(z_col)
            return v if v is not None and math.isfinite(v) else float("inf")

        best = min(grp, key=_z)
        pathways = sorted({g["Pathway"] for g in grp})
        row = {
            "SAMPLE_ID": sample,
            "Pathway": parent,
            "parent_L1": l1 if level == "L2" else parent,
            "parent_L2": parent if level == "L2" else best.get("parent_L2"),
            "modality": modality,
            "source": "MitoCarta",
            "rollup_level": level,
            "rel_Z": best.get("rel_Z"),
            "abs_Z": best.get("abs_Z"),
            "mitoPPS": _median_finite([g.get("mitoPPS") for g in grp]),
            "log2_mitoPPS": _median_finite([g.get("log2_mitoPPS") for g in grp]),
            "n_pathways": len(pathways),
            "pathways": "; ".join(pathways),
            "n_excluded": sum(int(g.get("n_excluded") or 0) for g in grp),
            "exclusion_stated": (
                f"rollup of {len(pathways)} pathways; "
                f"unobserved members excluded per-pathway"
            ),
        }
        out.append(row)
    return out


def _nan_to_none(v: Any) -> float | None:
    if v is None:
        return None
    try:
        f = float(v)
    except (TypeError, ValueError):
        return None
    if not math.isfinite(f):
        return None
    return f


def _median_finite(vals: list[Any]) -> float | None:
    xs = [float(v) for v in vals if v is not None and math.isfinite(float(v))]
    if not xs:
        return None
    return float(np.median(xs))


def long_table_to_matrix(
    long_rows: list[dict[str, Any]],
    *,
    value_col: str,
) -> tuple[np.ndarray, list[str], list[str]]:
    """Build genes × samples linear-abundance matrix from long outlier table.

    For protein, callers typically pass ``2 ** PROTEIN_LOG2FC`` as a relative
    linear scale when absolute intensity is unavailable (synthetic / fixture).
    """
    genes: set[str] = set()
    samples: set[str] = set()
    cells: dict[tuple[str, str], float] = {}
    for row in long_rows:
        g = parse_optional_str(row.get("geneID") or row.get("gene_id"))
        s = parse_optional_str(row.get("SAMPLE_ID") or row.get("sample_id"))
        v = parse_float_or_null(row.get(value_col))
        if g is None or s is None or v is None:
            continue
        g = g.upper()
        genes.add(g)
        samples.add(s)
        cells[(g, s)] = v
    gene_names = sorted(genes)
    sample_names = sorted(samples)
    mat = np.full((len(gene_names), len(sample_names)), np.nan, dtype=float)
    gi = {g: i for i, g in enumerate(gene_names)}
    si = {s: j for j, s in enumerate(sample_names)}
    for (g, s), v in cells.items():
        mat[gi[g], si[s]] = v
    return mat, gene_names, sample_names
