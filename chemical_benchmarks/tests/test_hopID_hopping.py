import numpy as np

from markgray.hopID.hopping import propagate_population


def test_multistate_population_conserves_probability_and_stays_nonnegative():
    generator = np.array(
        [
            [-3.0, 0.5, 0.0, 0.0],
            [2.0, -1.5, 0.0, 0.0],
            [1.0, 0.0, -1.0, 0.0],
            [0.0, 1.0, 1.0, 0.0],
        ]
    )
    initial = np.array([1.0, 0.0, 0.0, 0.0])
    populations = propagate_population(generator, initial, [0.0, 0.1, 1.0, 10.0])

    assert np.all(populations >= 0.0)
    np.testing.assert_allclose(populations.sum(axis=0), 1.0, atol=1e-12)
    np.testing.assert_allclose(populations[:, 0], initial, atol=1e-12)
    assert populations[3, -1] > 0.99


def test_two_state_multistate_propagation_matches_asymmetric_closed_form():
    forward, reverse, initial_state1 = 2.0, 5.0, 0.3
    generator = np.array([[-forward, reverse], [forward, -reverse]])
    times = np.array([0.0, 0.2, 1.0])
    populations = propagate_population(generator, [1.0 - initial_state1, initial_state1], times)
    equilibrium = forward / (forward + reverse)
    expected_state1 = equilibrium + (initial_state1 - equilibrium) * np.exp(
        -(forward + reverse) * times
    )

    np.testing.assert_allclose(populations[1], expected_state1, atol=1e-12)


def test_competing_path_order_matches_independent_mean_first_passage_calculation():
    # S→A→D has mean time 1/2 + 1 = 1.5; S→B→D has mean time 1 + 1/4 = 1.25.
    # Each column generator uses s^-1 rates and makes D absorbing.
    path_a = np.array([[-2.0, 0.0, 0.0], [2.0, -1.0, 0.0], [0.0, 1.0, 0.0]])
    path_b = np.array([[-1.0, 0.0, 0.0], [1.0, -4.0, 0.0], [0.0, 4.0, 0.0]])
    at_1_5_seconds = [1.5]
    transfer_a = propagate_population(path_a, [1.0, 0.0, 0.0], at_1_5_seconds)[2, 0]
    transfer_b = propagate_population(path_b, [1.0, 0.0, 0.0], at_1_5_seconds)[2, 0]

    assert 1.0 / 1.0 + 1.0 / 4.0 < 1.0 / 2.0 + 1.0 / 1.0
    assert transfer_b > transfer_a
