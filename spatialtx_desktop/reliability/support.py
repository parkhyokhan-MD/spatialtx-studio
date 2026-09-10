"""Support gates only: never transform scientific scores."""
import numpy as np


def support_state(count, fraction, config):
    if count == 0:
        return "FAIL", "no_defined_spots"
    if count < config.minimum_valid_spots:
        return "FAIL", "support_count_below_minimum"
    if not np.isfinite(fraction) or fraction < config.warning_valid_fraction:
        return "FAIL", "support_fraction_below_minimum"
    if fraction < config.minimum_valid_fraction:
        return "CAUTION", "support_fraction_below_pass_threshold"
    return "PASS", "ok"


def metric_support(result, metric, config):
    """Return an independent mask and support record for B/A/D/CA metrics.

    B/A/strength use total spots; D/fraction preserve conditional defined
    support plus upstream valid Activity support. Nonfinite derived values
    on otherwise mathematically defined inputs fail conservatively.
    """
    valid = np.asarray(result.valid_input, dtype=bool)
    attr = {"B": "balance_B", "A": "activity_A", "D": "direction_D",
            "CA_strength": "ca_strength", "CA_fraction": "ca_fraction"}[metric]
    values = np.asarray(getattr(result, attr), dtype=float)
    total = len(valid)
    criterion = (np.asarray(result.balance_finite_input, dtype=bool)
                 if metric == "B" else valid.copy())
    denominator = total
    denominator_name = "total_spot_count"
    if metric in {"D", "CA_fraction"}:
        criterion = criterion & np.asarray(
            result.direction_defined if metric == "D" else result.ca_defined, dtype=bool)
        denominator = int(valid.sum())
        denominator_name = "valid_input_n"
    mask = criterion & np.isfinite(values)
    count = int(mask.sum())
    fraction = count / denominator if denominator else 0.0
    status, reason = support_state(count, fraction, config)
    if (criterion & ~np.isfinite(values)).any():
        status, reason = "FAIL", "nonfinite_metric"
    if metric in {"D", "CA_fraction"}:
        upstream, upstream_reason = support_state(int(valid.sum()), valid.sum()/total if total else 0., config)
        if upstream == "FAIL" or (upstream == "CAUTION" and status == "PASS"):
            status = upstream
            reason += ";upstream_score_invalid:" + upstream_reason
    return mask, {"support_n": count, "support_denominator_n": denominator,
                  "support_denominator": denominator_name, "support_fraction": fraction,
                  "qc_status": status, "inference_eligible": status == "PASS", "qc_reason": reason}
