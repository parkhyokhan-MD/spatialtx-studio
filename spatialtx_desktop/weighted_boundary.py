"""Experimental activity-weighted direction contrast for pairs of spots."""
import numpy as np
from .reliability.core import compute_axis_reliability
from .reliability.models import ReliabilityConfig


def weighted_boundary(C, S, c, s, i, j):
    """Return spot axes, |ΔD|, and W on the supplied edges.

    C and S are the signed baseline fields. Only the nonnegative, pre-centering
    program means c and s enter the directional calculation. Undefined directions
    propagate to adjacent edges as NaN. Eligibility is applied by the caller.
    """
    config = ReliabilityConfig()
    axes = compute_axis_reliability(C, S, activity_C=c, activity_S=s, config=config)
    a, d = axes.activity_A, axes.direction_D
    delta = np.abs(d[i] - d[j])
    weight = 2 * a[i] * a[j] / (a[i] + a[j] + config.epsilon)
    return axes, delta, delta * weight
