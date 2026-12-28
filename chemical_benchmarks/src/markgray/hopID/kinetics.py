"""Analytical kinetic models with explicit rate and time units."""

from __future__ import annotations

import math
from collections.abc import Sequence

import numpy as np


def asymmetric_two_state_occupancy(
    initial_probability_state1: float,
    forward_rate_per_second: float,
    reverse_rate_per_second: float,
    sample_times_seconds: Sequence[float],
) -> np.ndarray:
    """Return expected state-1 occupancy for a two-state relaxation.

    ``forward_rate_per_second`` is the 0→1 rate and
    ``reverse_rate_per_second`` is the 1→0 rate. The value at time zero is
    ``initial_probability_state1``. Times must be nonnegative and strictly
    increasing. At least one directional rate must be positive.
    """

    values = (
        initial_probability_state1,
        forward_rate_per_second,
        reverse_rate_per_second,
    )
    if any(not math.isfinite(value) for value in values):
        raise ValueError("probability and rates must be finite")
    if not 0.0 <= initial_probability_state1 <= 1.0:
        raise ValueError("initial state-1 probability must be in [0, 1]")
    if forward_rate_per_second < 0.0 or reverse_rate_per_second < 0.0:
        raise ValueError("rates must be nonnegative")

    total_rate = forward_rate_per_second + reverse_rate_per_second
    if total_rate <= 0.0:
        raise ValueError("at least one transition rate must be positive")

    times = np.asarray(sample_times_seconds, dtype=float)
    if times.ndim != 1 or times.size == 0 or not np.all(np.isfinite(times)):
        raise ValueError("sample times must be a nonempty finite vector")
    if np.any(times < 0.0) or np.any(np.diff(times) <= 0.0):
        raise ValueError("sample times must be nonnegative and strictly increasing")

    equilibrium_probability = forward_rate_per_second / total_rate
    return equilibrium_probability + (
        initial_probability_state1 - equilibrium_probability
    ) * np.exp(-total_rate * times)
