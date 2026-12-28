"""Frozen two-state expected-occupancy and reader boundaries for T153–164."""

from __future__ import annotations

import math


def occupancy_state1(label: int, time_seconds: float, relaxation_time_seconds: float) -> float:
    """Return expected state-1 occupancy for the symmetric two-state model."""
    if type(label) is not int or label not in (0, 1):
        raise ValueError("label must be integer 0 or 1")
    try:
        valid_time = math.isfinite(time_seconds) and time_seconds >= 0
        valid_tau = math.isfinite(relaxation_time_seconds) and relaxation_time_seconds > 0
    except TypeError as error:
        raise ValueError("time and relaxation time must be numeric") from error
    if not valid_time:
        raise ValueError("time must be finite and nonnegative")
    if not valid_tau:
        raise ValueError("relaxation time must be finite and positive")
    return 0.5 + (label - 0.5) * math.exp(-time_seconds / relaxation_time_seconds)


def classify_scalar(value: float) -> int | None:
    """Classify an occupancy by its side of 0.5; return None for a tie."""
    try:
        valid = math.isfinite(value) and 0.0 <= value <= 1.0
    except TypeError as error:
        raise ValueError("occupancy must be numeric and present") from error
    if not valid:
        raise ValueError("occupancy must be finite and in [0, 1]")
    if value == 0.5:
        return None
    return int(value > 0.5)
