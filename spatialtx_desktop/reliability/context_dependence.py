"""Descriptive, sample-local dependence between the C/S metrics and H/V.

H and V are observational scalar contexts, never opposing poles. Correlations
use the same finite spots within one slide. Statistical inference is withheld
until a spatially calibrated null is available; finite sample support alone is
not evidence that spot observations are independent.
"""
from __future__ import annotations

from collections.abc import Mapping

import numpy as np
import pandas as pd
from scipy import stats

from .dependence import _direction_inference_support
from .models import AxisReliabilityResult, ReliabilityConfig


CONTEXT_DEPENDENCE_COLUMNS = [
    "pair_label", "sample_role", "sample_id", "metric_i", "metric_j",
    "pearson_correlation", "spearman_correlation", "valid_spot_count",
    "total_spot_count", "valid_fraction", "qc_status", "qc_reason",
    "support_eligible", "inference_eligible", "inference_reason",
    "permutation_p_value", "bh_fdr", "score_source_i", "score_source_j",
    "score_scale_i", "score_scale_j", "source_status_i", "source_status_j",
    "source_valid_spot_count_i", "source_valid_spot_count_j",
    "source_valid_fraction_i", "source_valid_fraction_j",
]


def _aligned(values, n: int, label: str, *, dtype=float) -> np.ndarray:
    array = np.asarray(values, dtype=dtype)
    if array.shape != (n,):
        raise ValueError(f"{label} must be a one-dimensional array with {n} aligned spots.")
    return array


def _fraction(count: int, total: int) -> float:
    return float(count / total) if total else np.nan


def _correlations(x: np.ndarray, y: np.ndarray) -> tuple[float, float]:
    # Three observations are the minimum for a useful descriptive comparison;
    # support eligibility uses the larger configurable threshold separately.
    if len(x) < 3 or np.ptp(x) == 0 or np.ptp(y) == 0:
        return np.nan, np.nan
    return float(np.corrcoef(x, y)[0, 1]), float(stats.spearmanr(x, y).statistic)


def compute_context_dependence(
    axis: AxisReliabilityResult,
    contexts: Mapping[str, np.ndarray | None],
    config: ReliabilityConfig | Mapping | None = None,
    *,
    pair_label: str,
    sample_role: str,
    context_statuses: Mapping[str, str] | None = None,
    source_metadata: Mapping | None = None,
) -> pd.DataFrame:
    """Return B/A/D versus requested H/V, plus H versus V when both requested.

    An absent context key means disabled; an explicit ``None`` means requested
    but unavailable and produces explicit failed rows. Arrays must already be
    aligned to this sample's spot order. Values and masks are never modified.

    ``valid_fraction`` uses all sample spots as its denominator. The source
    support gates, joint-support gate, and existing Direction support gate are
    all applied. A finite coefficient can remain visible below these gates as
    a descriptive result, with ``support_eligible=False``. ``source_metadata``
    accepts a sample_id and per-metric score_source, score_scale, and status.
    """
    cfg = ReliabilityConfig.from_value(config)
    cfg.validate()
    unknown = set(contexts) - {"H", "V"}
    if unknown:
        raise ValueError(f"Unknown scalar context(s): {', '.join(sorted(unknown))}")
    if not cfg.dependence_qc or not contexts:
        return pd.DataFrame(columns=CONTEXT_DEPENDENCE_COLUMNS)

    n = len(axis.C)
    valid_input = _aligned(axis.valid_input, n, "valid_input", dtype=bool)
    balance_mask = _aligned(axis.balance_finite_input, n, "balance_finite_input", dtype=bool)
    defined = _aligned(axis.direction_defined, n, "direction_defined", dtype=bool)
    values = {
        "B": _aligned(axis.balance_B, n, "balance_B"),
        "A": _aligned(axis.activity_A, n, "activity_A"),
        "D": _aligned(axis.direction_D, n, "direction_D"),
    }
    masks = {
        "B": balance_mask & np.isfinite(values["B"]),
        "A": valid_input & np.isfinite(values["A"]),
        "D": valid_input & defined & np.isfinite(values["D"]),
    }
    metadata = dict(source_metadata or {})
    statuses = dict(context_statuses or {})
    defaults = {
        "B": (axis.balance_score_source, axis.balance_score_domain),
        "A": (axis.activity_score_source, axis.activity_score_domain),
        "D": (axis.activity_score_source, "dimensionless_direction"),
        "H": ("H_observational_context", "unspecified"),
        "V": ("V_observational_context", "unspecified"),
    }
    source_info: dict[str, dict] = {}
    requested = [name for name in ("H", "V") if name in contexts]
    for name in requested:
        supplied = contexts[name]
        values[name] = (
            np.full(n, np.nan) if supplied is None else _aligned(supplied, n, name)
        )
        masks[name] = np.isfinite(values[name])
    for name in values:
        details = dict(metadata.get(name, {}) or {})
        default_status = "unavailable" if name in contexts and contexts[name] is None else "ok"
        status = str(statuses.get(name, details.get("status", default_status)))
        # A missing array cannot be made available by metadata alone.
        if name in contexts and contexts[name] is None and status.lower() in {"ok", "available"}:
            status = "unavailable"
        source_info[name] = {
            "score_source": str(details.get("score_source", defaults[name][0])),
            "score_scale": str(details.get("score_scale", defaults[name][1])),
            "status": status,
            "available": status.strip().lower() in {"ok", "available"},
        }

    comparisons = [(metric, context) for metric in ("B", "A", "D") for context in requested]
    if len(requested) == 2:
        comparisons.append(("H", "V"))
    source_counts = {name: int(mask.sum()) for name, mask in masks.items()}
    direction_support, direction_reason = _direction_inference_support(axis, cfg)
    rows = []
    for left, right in comparisons:
        common = masks[left] & masks[right]
        count = int(common.sum())
        fraction = _fraction(count, n)
        pearson, spearman = _correlations(values[left][common], values[right][common])
        reasons = []
        unavailable = False
        for name in (left, right):
            if not source_info[name]["available"]:
                unavailable = True
                reasons.append(f"{name}_source_status:{source_info[name]['status']}")
            if source_counts[name] < int(cfg.minimum_valid_spots):
                reasons.append(f"{name}_source_insufficient_valid_spots")
            if n == 0 or _fraction(source_counts[name], n) < float(cfg.minimum_valid_fraction):
                reasons.append(f"{name}_source_low_valid_fraction")
        if "D" in (left, right) and not direction_support:
            reasons.append(f"D_{direction_reason}")
        if count < int(cfg.minimum_valid_spots):
            reasons.append("common_insufficient_valid_spots")
        if n == 0 or fraction < float(cfg.minimum_valid_fraction):
            reasons.append("common_low_valid_fraction")
        undefined = not np.isfinite(pearson) or not np.isfinite(spearman)
        if undefined:
            reasons.append("constant_or_insufficient_finite_variation")
        support_eligible = not reasons
        if unavailable:
            qc_status = "source_unavailable"
        elif reasons:
            qc_status = "undefined_constant_or_invalid" if undefined else "insufficient_support"
        elif max(abs(pearson), abs(spearman)) >= float(cfg.dependence_abs_correlation_warning):
            qc_status = "warning_high_dependence"
            reasons.append("high_absolute_correlation_biological_coupling_possible")
        else:
            qc_status = "ok"
        row = {
            "pair_label": str(pair_label),
            "sample_role": str(sample_role),
            "sample_id": str(metadata.get("sample_id", f"{pair_label}:{sample_role}")),
            "metric_i": left,
            "metric_j": right,
            "pearson_correlation": pearson,
            "spearman_correlation": spearman,
            "valid_spot_count": count,
            "total_spot_count": n,
            "valid_fraction": fraction,
            "qc_status": qc_status,
            "qc_reason": ";".join(dict.fromkeys(reasons)) if reasons else "ok",
            "support_eligible": support_eligible,
            "inference_eligible": False,
            "inference_reason": "spatial_null_not_calibrated",
            "permutation_p_value": np.nan,
            "bh_fdr": np.nan,
        }
        for suffix, name in (("i", left), ("j", right)):
            row[f"score_source_{suffix}"] = source_info[name]["score_source"]
            row[f"score_scale_{suffix}"] = source_info[name]["score_scale"]
            row[f"source_status_{suffix}"] = source_info[name]["status"]
            row[f"source_valid_spot_count_{suffix}"] = source_counts[name]
            row[f"source_valid_fraction_{suffix}"] = _fraction(source_counts[name], n)
        rows.append(row)
    return pd.DataFrame(rows, columns=CONTEXT_DEPENDENCE_COLUMNS)
