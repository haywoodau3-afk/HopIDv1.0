from __future__ import annotations

import math
import unittest

import numpy as np

from markgray.hopID.kinetics import asymmetric_two_state_occupancy


class AsymmetricTwoStateOccupancyTests(unittest.TestCase):
    def test_asymmetric_rates_reach_forward_fraction_and_use_rate_sum(self):
        rate_sum = 0.04
        half_life = math.log(2.0) / rate_sum

        occupancy = asymmetric_two_state_occupancy(
            initial_probability_state1=0.2,
            forward_rate_per_second=0.03,
            reverse_rate_per_second=0.01,
            sample_times_seconds=[0.0, half_life, 1000.0],
        )

        np.testing.assert_allclose(occupancy, [0.2, 0.475, 0.75], atol=1e-12)

    def test_equal_rates_reduce_to_symmetric_relaxation(self):
        tau_seconds = 4.0
        times = np.array([0.0, 1.0, 4.0, 8.0])
        rate = 1.0 / (2.0 * tau_seconds)

        occupancy = asymmetric_two_state_occupancy(1.0, rate, rate, times)
        expected = 0.5 + 0.5 * np.exp(-times / tau_seconds)

        np.testing.assert_allclose(occupancy, expected, rtol=0.0, atol=1e-14)

    def test_input_validation_rejects_unidentifiable_zero_rate_system(self):
        with self.assertRaisesRegex(ValueError, "at least one transition rate"):
            asymmetric_two_state_occupancy(0.5, 0.0, 0.0, [0.0])

    def test_input_validation_rejects_negative_rates_and_unsorted_times(self):
        with self.assertRaisesRegex(ValueError, "rates must be nonnegative"):
            asymmetric_two_state_occupancy(0.5, -0.1, 0.2, [0.0, 1.0])
        with self.assertRaisesRegex(ValueError, "strictly increasing"):
            asymmetric_two_state_occupancy(0.5, 0.1, 0.2, [0.0, 1.0, 1.0])
