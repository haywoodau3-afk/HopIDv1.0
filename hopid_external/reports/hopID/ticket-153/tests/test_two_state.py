import math

import pytest

from two_state import classify_scalar, occupancy_state1


@pytest.mark.parametrize("label", [0, 1])
def test_expected_occupancy_preserves_initial_state_and_relaxes_to_half(label):
    tau = 2.5
    assert occupancy_state1(label, 0.0, tau) == float(label)
    observed = occupancy_state1(label, tau, tau)
    expected = 0.5 + (label - 0.5) * math.exp(-1.0)
    assert observed == pytest.approx(expected, abs=1e-15)
    assert 0.0 <= observed <= 1.0


def test_scaled_occupancy_is_invariant_to_common_rate_scale():
    # tau values correspond to equal-rate generators with different k.
    for label in (0, 1):
        values = [occupancy_state1(label, 0.137 * tau, tau) for tau in (0.01, 0.2, 3.0)]
        assert values[0] == pytest.approx(values[1], abs=1e-15)
        assert values[1] == pytest.approx(values[2], abs=1e-15)


def test_scalar_reader_abstains_on_tie_and_decodes_each_side():
    assert classify_scalar(0.5) is None
    assert classify_scalar(0.499) == 0
    assert classify_scalar(0.501) == 1


def test_scalar_reader_rejects_missing_observation_instead_of_imputing():
    with pytest.raises(ValueError):
        classify_scalar(None)


def test_independent_rk4_integration_matches_analytic_solution():
    def derivative(value, rate):
        return rate * (1.0 - 2.0 * value)

    for label in (0, 1):
        initial = float(label)
        rate = 0.7
        elapsed = 0.8
        steps = 10000
        h = elapsed / steps
        value = initial
        for _ in range(steps):
            k1 = derivative(value, rate)
            k2 = derivative(value + h * k1 / 2, rate)
            k3 = derivative(value + h * k2 / 2, rate)
            k4 = derivative(value + h * k3, rate)
            value += h * (k1 + 2 * k2 + 2 * k3 + k4) / 6
        tau = 1.0 / (2.0 * rate)
        assert value == pytest.approx(occupancy_state1(label, elapsed, tau), abs=1e-12)


def test_rounding_and_late_saturation_produce_an_explicit_tie():
    tau = 0.3
    for label in (0, 1):
        rounded = round(occupancy_state1(label, 5 * tau, tau), 2)
        late = occupancy_state1(label, 100 * tau, tau)
        assert rounded == 0.5
        assert classify_scalar(rounded) is None
        assert late == 0.5
        assert classify_scalar(late) is None


@pytest.mark.parametrize(
    "label,time,tau",
    [(-1, 0.0, 1.0), (2, 0.0, 1.0), (0, -0.1, 1.0), (1, 0.1, 0.0)],
)
def test_invalid_observation_inputs_are_rejected(label, time, tau):
    with pytest.raises(ValueError):
        occupancy_state1(label, time, tau)
