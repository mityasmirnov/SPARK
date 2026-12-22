"""Leave-one-control scaled-*t* null calibration (mirrors ``src/mitotyping``).

Used by ``mitotyping_protein.R`` / complex mitotyping tracks. Non-finite LOO
*Z* values are excluded; exclusions are counted and returned in metadata.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Any, Iterable

import numpy as np
from scipy import optimize, stats

DEFAULT_DF_GRID: tuple[int, ...] = tuple(list(range(2, 31)) + [35, 40, 50, 75, 100, 200])


@dataclass(frozen=True)
class ScaledTFit:
    df: float
    scale: float
    n_null: int
    n_excluded_non_finite: int
    method: str = "scaled_t"
    tail: str = "left"

    def as_dict(self) -> dict[str, Any]:
        return {
            "method": self.method,
            "tail": self.tail,
            "df": self.df,
            "scale": self.scale,
            "n_null": self.n_null,
            "n_excluded_non_finite": self.n_excluded_non_finite,
        }


def _finite_z(values: Iterable[float]) -> tuple[np.ndarray, int]:
    if isinstance(values, np.ndarray) and values.dtype.kind == "f":
        ok = np.isfinite(values)
        return values[ok].astype(float), int((~ok).sum())
    excluded = 0
    kept: list[float] = []
    for v in values:
        if v is None:
            excluded += 1
            continue
        try:
            f = float(v)
        except (TypeError, ValueError):
            excluded += 1
            continue
        if not math.isfinite(f):
            excluded += 1
            continue
        kept.append(f)
    return np.asarray(kept, dtype=float), excluded


def fit_scaled_t_null(
    z_values: Iterable[float],
    *,
    tail: str = "left",
    df_grid: Iterable[int] = DEFAULT_DF_GRID,
    min_null: int = 20,
) -> ScaledTFit | None:
    """ML fit of scaled-*t* to LOO null *Z* (``fit_null_tail_directional`` in R)."""
    z, n_excluded = _finite_z(z_values)
    if tail == "left":
        z = z[z < 0]
    elif tail == "right":
        z = z[z > 0]
    if len(z) < min_null:
        return None

    best_obj = math.inf
    best_df = 10.0
    best_scale = 1.0
    z2 = z * z
    for df in df_grid:
        if df < 2:
            continue
        const = len(z) * float(stats.t.logpdf(0.0, df=df))

        def nll(log_scale: float, _df: int = df, _const: float = const) -> float:
            s = math.exp(log_scale)
            if s <= 0 or not math.isfinite(s):
                return math.inf
            # the t log-density written out: scipy's logpdf gives the same value about ten times slower
            return float((_df + 1) / 2 * np.log1p(z2 / (s * s * _df)).sum() + len(z) * log_scale - _const)

        try:
            opt = optimize.minimize_scalar(
                nll, bounds=(-3.0, 3.0), method="bounded"
            )
        except ValueError:
            continue
        if opt.success and opt.fun < best_obj:
            best_obj = float(opt.fun)
            best_df = float(df)
            best_scale = float(math.exp(opt.x))

    if not math.isfinite(best_obj):
        return None
    return ScaledTFit(
        df=best_df,
        scale=best_scale,
        n_null=int(len(z)),
        n_excluded_non_finite=n_excluded,
        tail=tail,
    )


def scaled_t_pvalue(
    z: float | None,
    fit: ScaledTFit,
    *,
    tail: str | None = None,
) -> float | None:
    """Directional or two-sided p from a fitted scaled-*t* null."""
    if z is None or not math.isfinite(z):
        return None
    use_tail = tail or fit.tail
    s = fit.scale
    if s <= 0 or not math.isfinite(s):
        return None
    t = z / s
    if use_tail == "two":
        return float(2 * stats.t.cdf(-abs(t), df=fit.df))
    if use_tail == "left":
        return float(stats.t.cdf(t, df=fit.df))
    if use_tail == "right":
        return float(stats.t.cdf(-t, df=fit.df))
    raise ValueError(f"unknown tail: {use_tail}")


def collect_control_loo_z(
    rel_z: np.ndarray,
    pathway_names: list[str],
    sample_names: list[str],
    control_samples: list[str],
) -> tuple[list[dict[str, Any]], int]:
    """Pool LOO robust *Z* for control samples (pathway × control rows)."""
    ctrl = [s for s in control_samples if s in sample_names]
    rows: list[dict[str, Any]] = []
    excluded = 0
    for j, sample in enumerate(sample_names):
        if sample not in ctrl:
            continue
        for i, pathway in enumerate(pathway_names):
            z = rel_z[i, j] if i < rel_z.shape[0] and j < rel_z.shape[1] else np.nan
            if not math.isfinite(float(z)):
                excluded += 1
                continue
            rows.append({"Pathway": pathway, "SAMPLE_ID": sample, "Z": float(z)})
    return rows, excluded


def bh_within_sample(pvalues: dict[tuple[str, str], float | None]) -> dict[tuple[str, str], float | None]:
    """Benjamini–Hochberg FDR within each sample (mitotyping per-patient family)."""
    by_sample: dict[str, list[tuple[tuple[str, str], float]]] = {}
    for key, p in pvalues.items():
        if p is None or not math.isfinite(p):
            continue
        sample = key[1]
        by_sample.setdefault(sample, []).append((key, float(p)))
    padj: dict[tuple[str, str], float | None] = {k: None for k in pvalues}
    for _sample, pairs in by_sample.items():
        m = len(pairs)
        order = sorted(range(m), key=lambda i: pairs[i][1])
        qs = [1.0] * m
        prev = 1.0
        for rank in range(m, 0, -1):
            idx = order[rank - 1]
            p = pairs[idx][1]
            q = min(prev, p * m / rank)
            qs[idx] = q
            prev = q
        for idx, (key, _p) in enumerate(pairs):
            padj[key] = qs[idx]
    return padj


def calibrate_relative_z_table(
    tidy_rows: list[dict[str, Any]],
    control_samples: list[str],
    *,
    tail: str = "left",
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """Attach ``rel_pvalue_emp`` / ``rel_padj_emp`` using scaled-*t* on control LOO *Z*."""
    if not tidy_rows or not control_samples:
        return tidy_rows, {"skipped": True, "reason": "no_rows_or_controls"}

    pathways = sorted({str(r["Pathway"]) for r in tidy_rows if r.get("Pathway")})
    samples = sorted({str(r["SAMPLE_ID"]) for r in tidy_rows if r.get("SAMPLE_ID")})
    pi = {p: i for i, p in enumerate(pathways)}
    sj = {s: j for j, s in enumerate(samples)}
    rel_z = np.full((len(pathways), len(samples)), np.nan, dtype=float)
    for r in tidy_rows:
        p = r.get("Pathway")
        s = r.get("SAMPLE_ID")
        if p is None or s is None:
            continue
        z = r.get("rel_Z")
        if z is None:
            continue
        try:
            fz = float(z)
        except (TypeError, ValueError):
            continue
        if math.isfinite(fz):
            rel_z[pi[str(p)], sj[str(s)]] = fz

    null_rows, matrix_excluded = collect_control_loo_z(
        rel_z, pathways, samples, control_samples
    )
    fit = fit_scaled_t_null((r["Z"] for r in null_rows), tail=tail)
    meta: dict[str, Any] = {
        "n_null_rows": len(null_rows),
        "n_excluded_non_finite": matrix_excluded,
        "n_controls": len([s for s in control_samples if s in samples]),
        "tail": tail,
    }
    if fit is None:
        meta["skipped"] = True
        meta["reason"] = "insufficient_finite_loo_null"
        return tidy_rows, meta

    meta["fit"] = fit.as_dict()
    pvals: dict[tuple[str, str], float | None] = {}
    for r in tidy_rows:
        pathway = str(r.get("Pathway") or "")
        sample = str(r.get("SAMPLE_ID") or "")
        key = (pathway, sample)
        pvals[key] = scaled_t_pvalue(r.get("rel_Z"), fit, tail=tail)
    padj = bh_within_sample(pvals)

    out_rows: list[dict[str, Any]] = []
    for r in tidy_rows:
        row = dict(r)
        pathway = str(row.get("Pathway") or "")
        sample = str(row.get("SAMPLE_ID") or "")
        key = (pathway, sample)
        row["rel_pvalue_emp"] = pvals.get(key)
        row["rel_padj_emp"] = padj.get(key)
        row["null_method"] = "scaled_t_loo"
        out_rows.append(row)
    return out_rows, meta
