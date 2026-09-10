"""Sample-preserving exports for the descriptive H/V context audit."""
from __future__ import annotations

import json
import math
import textwrap
from pathlib import Path

import numpy as np
import pandas as pd


CONTEXT_COLUMNS = [
    "pair_label", "sample_role", "sample_id", "metric_i", "metric_j",
    "pearson_correlation", "spearman_correlation", "valid_spot_count",
    "total_spot_count", "valid_fraction", "qc_status", "qc_reason",
    "support_eligible", "inference_eligible", "inference_reason",
    "permutation_p_value", "bh_fdr", "score_source_i", "score_source_j",
]
SAMPLE_COLUMNS = ["pair_label", "sample_role", "sample_id"]
METRICS = ["B", "A", "D", "H", "V"]
MATRIX_COLUMNS = SAMPLE_COLUMNS + [
    "row_metric", "column_metric", "pearson_correlation", "spearman_correlation",
    "measured", "qc_status", "qc_reason", "support_eligible",
]
DESCRIPTIVE_CAPTION = (
    "Descriptive within-slide correlations; no specimen-level or treatment-effect inference. "
    "Gray / -- = unmeasured or undefined (including the diagonal). "
    "Dagger = insufficient support or low QC. * = high dependence warning, not significance; "
    "see context_dependence_long.csv."
)


class ContextDependenceExportError(RuntimeError):
    """A failed optional figure must not discard the completed numerical audit."""

    def __init__(self, message: str, *, available_files: list[Path], status: dict):
        super().__init__(message)
        self.available_files = list(available_files)
        self.status = dict(status)


def _json_safe(value):
    if isinstance(value, dict):
        return {str(key): _json_safe(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [_json_safe(item) for item in value]
    if isinstance(value, np.generic):
        return _json_safe(value.item())
    if isinstance(value, float) and not math.isfinite(value):
        return None
    if value is pd.NA:
        return None
    if isinstance(value, Path):
        return str(value)
    return value


def _supported(value) -> bool:
    return value is True or isinstance(value, np.bool_) and bool(value) or (
        isinstance(value, str) and value.strip().lower() == "true"
    )


def _low_qc(row: dict) -> bool:
    return not _supported(row.get("support_eligible")) or any(
        token in str(row.get("qc_status", "")).lower()
        for token in ("fail", "caution", "low", "invalid", "insufficient")
    )


def _qc_marker(row: dict) -> str:
    marker = "\u2020" if _low_qc(row) else ""
    if str(row.get("qc_status", "")).lower() == "warning_high_dependence":
        marker += "*"
    return marker


def _matrix_table(table: pd.DataFrame) -> pd.DataFrame:
    """Keep every sample and unknown cell explicit; never pool correlations."""
    rows = []
    for sample_key, sample in table.groupby(SAMPLE_COLUMNS, sort=False, dropna=False):
        observed = set(sample["metric_i"]) | set(sample["metric_j"])
        metrics = METRICS + sorted(observed - set(METRICS))
        pairs = {}
        for record in sample.to_dict("records"):
            left, right = str(record["metric_i"]), str(record["metric_j"])
            # Self-correlation was never part of the context audit.
            if left == right:
                continue
            key = tuple(sorted((left, right)))
            if key in pairs:
                raise ValueError(f"Duplicate context comparison for sample {sample_key}: {key}")
            pairs[key] = record
        for left in metrics:
            for right in metrics:
                record = pairs.get(tuple(sorted((left, right)))) if left != right else None
                rows.append({
                    **dict(zip(SAMPLE_COLUMNS, sample_key)),
                    "row_metric": left,
                    "column_metric": right,
                    "pearson_correlation": record["pearson_correlation"] if record else np.nan,
                    "spearman_correlation": record["spearman_correlation"] if record else np.nan,
                    "measured": record is not None,
                    "qc_status": record["qc_status"] if record else "not_measured",
                    "qc_reason": record["qc_reason"] if record else "comparison_not_requested",
                    "support_eligible": record["support_eligible"] if record else False,
                })
    return pd.DataFrame(rows, columns=MATRIX_COLUMNS)


def _placeholder_message(status: dict) -> str:
    state = str(status.get("status", "no_results"))
    reason = status.get("reason") or status.get("message") or status.get("qc_reason")
    if not reason:
        reason = (
            "H/V context axes not enabled."
            if any(word in state.lower() for word in ("disabled", "off", "not_enabled"))
            else "No context-dependence rows were produced. See context_dependence_qc.json."
        )
    return f"Status: {state}\n\n" + textwrap.fill(str(reason), width=85)


def _plot_heatmap(matrix: pd.DataFrame, status: dict, output: Path) -> None:
    # Use a standalone canvas: importing the exporter must not switch the GUI backend.
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    from matplotlib import colormaps

    samples = list(matrix.groupby(SAMPLE_COLUMNS, sort=False, dropna=False))
    if not samples:
        fig = Figure(figsize=(10, 3.8), constrained_layout=True)
        FigureCanvasAgg(fig)
        ax = fig.subplots()
        ax.axis("off")
        ax.set_title("Context-dependence audit", fontsize=16)
        ax.text(0.5, 0.5, _placeholder_message(status), ha="center", va="center", fontsize=11)
        fig.text(0.5, 0.02, "Descriptive within-slide audit; no correlations imputed.",
                 ha="center", fontsize=8, color="#475569")
    else:
        shown = samples[:12]
        columns = min(3, len(shown))
        grid_rows = math.ceil(len(shown) / columns)
        fig = Figure(figsize=(4.8 * columns, 4.5 * grid_rows + 1.2), constrained_layout=True)
        FigureCanvasAgg(fig)
        axes = fig.subplots(grid_rows, columns, squeeze=False)
        cmap = colormaps["RdBu_r"].copy()
        cmap.set_bad("#e2e8f0")
        for ax, (sample_key, sample) in zip(axes.flat, shown):
            metrics = sample["row_metric"].drop_duplicates().tolist()
            lookup = {(row["row_metric"], row["column_metric"]): row
                      for row in sample.to_dict("records")}
            values = np.full((len(metrics), len(metrics)), np.nan)
            markers = np.full(values.shape, "", dtype=object)
            for i, left in enumerate(metrics):
                for j, right in enumerate(metrics):
                    row = lookup[(left, right)]
                    field = "pearson_correlation" if i > j else "spearman_correlation"
                    value = row[field]
                    if row["measured"] and pd.notna(value) and np.isfinite(float(value)):
                        values[i, j] = float(value)
                        markers[i, j] = _qc_marker(row)
            plot = ax.imshow(np.ma.masked_invalid(values), vmin=-1, vmax=1, cmap=cmap)
            ax.set_xticks(range(len(metrics)), metrics)
            ax.set_yticks(range(len(metrics)), metrics)
            for i in range(len(metrics)):
                for j in range(len(metrics)):
                    value = values[i, j]
                    label = "--" if not np.isfinite(value) else f"{value:+.2f}" + markers[i, j]
                    ax.text(j, i, label, ha="center", va="center", fontsize=8,
                            color="white" if np.isfinite(value) and abs(value) > 0.65 else "#0f172a")
            pair, role, sample_id = sample_key
            ax.set_title(f"{pair} | {role}\n" + textwrap.fill(str(sample_id), width=42), fontsize=10)
            ax.set_xlabel("Lower triangle: Pearson | Upper triangle: Spearman", fontsize=8)
        for ax in list(axes.flat)[len(shown):]:
            ax.axis("off")
        fig.colorbar(plot, ax=list(axes.flat), shrink=0.70, label="Correlation (fixed -1 to +1)")
        extra = f" First 12 of {len(samples)} samples shown; CSV includes every sample." if len(samples) > 12 else ""
        fig.suptitle("Context-dependence audit | each sample shown separately", fontsize=16)
        fig.supxlabel(textwrap.fill(DESCRIPTIVE_CAPTION + extra, width=110), fontsize=8, color="#475569")
    fig.savefig(output, dpi=150)
    fig.clear()


def write_context_dependence_sidecars(
    run_dir: str | Path, table: pd.DataFrame, status: dict,
) -> list[Path]:
    """Export independent slide audits without changing input rows or status.

    A plot failure raises ``ContextDependenceExportError`` after the numerical
    CSVs and explicit failure QC are saved. Callers can keep ``available_files``
    and continue exporting the pre-existing analysis with the supplied status.
    """
    root = Path(run_dir)
    root.mkdir(parents=True, exist_ok=True)
    if not table.empty:
        missing = set(CONTEXT_COLUMNS) - set(table.columns)
        if missing:
            raise ValueError(f"Context-dependence table is missing columns: {', '.join(sorted(missing))}")
    # Preserve optional score-domain/provenance fields supplied by the engine.
    # A fixed reindex would silently strip those fields from the audit trail.
    extra_columns = [column for column in table.columns if column not in CONTEXT_COLUMNS]
    data = table.copy(deep=True).reindex(columns=CONTEXT_COLUMNS + extra_columns)
    matrix = _matrix_table(data)
    files = [root / name for name in (
        "context_dependence_long.csv", "context_dependence_matrix.csv",
        "context_dependence_qc.json", "context_dependence_heatmap.png",
    )]
    data.to_csv(files[0], index=False, na_rep="")
    matrix.to_csv(files[1], index=False, na_rep="")
    payload = {
        **dict(status),
        "status": status.get("status", "available" if len(data) else "no_results"),
        "schema_version": "v0.68-context-dependence-v1",
        "row_count": len(data),
        "sample_count": len(data[SAMPLE_COLUMNS].drop_duplicates()),
        "matrix_row_count": len(matrix),
        "matrix_policy": "per_sample_symmetric; unmeasured_and_diagonal_remain_missing",
        "plot_policy": "one_panel_per_sample; lower_Pearson_upper_Spearman; fixed_minus1_plus1",
        "plot_sample_limit": 12,
        "interpretation": "descriptive_within_slide_correlation",
        "specimen_level_inference": False,
        "treatment_effect_claim_allowed": False,
        "missing_value_policy": "CSV_empty_and_JSON_null; never_imputed_zero",
        "output_files": [path.name for path in files[:3]],
    }
    files[2].write_text(json.dumps(_json_safe(payload), ensure_ascii=False, indent=2, allow_nan=False),
                        encoding="utf-8")
    try:
        _plot_heatmap(matrix, payload, files[3])
    except Exception as exc:
        error = {"stage": "context_dependence_heatmap", "error": str(exc), "file": files[3].name}
        payload = {
            **payload,
            "calculation_status": payload["status"],
            "status": "export_error",
            "reason": "Context heatmap export failed; completed numerical CSVs remain available.",
            "export_errors": [*payload.get("export_errors", []), error],
            "calculation_errors": [*payload.get("calculation_errors", []), error],
            # A failed save may leave a partial PNG. Never advertise it as valid.
            "output_files": [path.name for path in files[:3]],
        }
        files[2].write_text(json.dumps(_json_safe(payload), ensure_ascii=False, indent=2, allow_nan=False),
                            encoding="utf-8")
        raise ContextDependenceExportError(
            f"Context heatmap export failed: {exc}", available_files=files[:3], status=payload,
        ) from exc
    payload["output_files"] = [path.name for path in files]
    files[2].write_text(json.dumps(_json_safe(payload), ensure_ascii=False, indent=2, allow_nan=False),
                        encoding="utf-8")
    return files
