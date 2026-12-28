"""Hypothetical hopping responses for digital HopID experiments.

Rates follow the semiclassical distance-and-driving-force expression used in
Gray and Winkler's hopping maps. Inputs are assumptions supplied by the
experiment, not estimates of metal occupancy or measured protein kinetics.
"""

from __future__ import annotations

from dataclasses import dataclass
import math
from typing import Sequence

import numpy as np
from scipy.linalg import expm


PLANCK_EV_SECONDS = 4.135667696e-15
BOLTZMANN_EV_PER_KELVIN = 8.617333262e-5


@dataclass(frozen=True)
class MarcusParameters:
    """Parameters for the single-step semiclassical hopping expression.

    Energy quantities are in eV, distances in ångströms, rates in s⁻¹,
    temperature in kelvin, and ``beta_per_angstrom`` in Å⁻¹.
    """

    reorganization_energy_ev: float
    coupling_reference_ev: float
    reference_distance_angstrom: float
    beta_per_angstrom: float
    temperature_kelvin: float

    def __post_init__(self) -> None:
        values = (
            self.reorganization_energy_ev,
            self.coupling_reference_ev,
            self.reference_distance_angstrom,
            self.beta_per_angstrom,
            self.temperature_kelvin,
        )
        if any(not math.isfinite(value) for value in values):
            raise ValueError("Marcus parameters must be finite")
        if self.reorganization_energy_ev <= 0.0:
            raise ValueError("reorganization energy must be positive")
        if self.coupling_reference_ev <= 0.0:
            raise ValueError("reference coupling must be positive")
        if self.reference_distance_angstrom <= 0.0:
            raise ValueError("reference distance must be positive")
        if self.beta_per_angstrom < 0.0:
            raise ValueError("distance-decay coefficient must be nonnegative")
        if self.temperature_kelvin <= 0.0:
            raise ValueError("temperature must be positive")


def marcus_hopping_rate(
    distance_angstrom: float,
    delta_g_ev: float,
    parameters: MarcusParameters,
) -> float:
    """Return the assumed single-step hopping rate in s⁻¹.

    Implements Eqs. 13–14 of Warren et al. (2013), equivalent to the
    semiclassical nonadiabatic Marcus form with exponential distance decay.
    The reverse step is obtained by changing the sign of ``delta_g_ev``.
    """

    if not isinstance(parameters, MarcusParameters):
        raise TypeError("parameters must be MarcusParameters")
    if not math.isfinite(distance_angstrom) or distance_angstrom <= 0.0:
        raise ValueError("distance must be finite and positive")
    if not math.isfinite(delta_g_ev):
        raise ValueError("driving force must be finite")

    thermal_energy = BOLTZMANN_EV_PER_KELVIN * parameters.temperature_kelvin
    reorganization = parameters.reorganization_energy_ev
    log_prefactor = 0.5 * math.log(
        4.0
        * math.pi**3
        / (
            PLANCK_EV_SECONDS**2
            * reorganization
            * thermal_energy
        )
    ) + 2.0 * math.log(parameters.coupling_reference_ev)
    log_rate = (
        log_prefactor
        - parameters.beta_per_angstrom
        * (distance_angstrom - parameters.reference_distance_angstrom)
        - (delta_g_ev + reorganization) ** 2
        / (4.0 * reorganization * thermal_energy)
    )
    if log_rate > math.log(np.finfo(float).max):
        raise ValueError("assumed rate exceeds the floating-point range")
    if log_rate < math.log(np.nextafter(0.0, 1.0)):
        return 0.0
    return math.exp(log_rate)


def path_generator(
    site_coordinates_angstrom: Sequence[Sequence[float]],
    step_driving_forces_ev: Sequence[float],
    parameters: MarcusParameters,
) -> np.ndarray:
    """Build a conservative column-generator for a linear hypothetical path.

    Each coordinate represents an assumed redox-site anchor. Adjacent sites
    exchange a charge in both directions. ``step_driving_forces_ev[i]`` is
    ΔG° for transfer from site ``i`` to ``i + 1``. No metal centre is inferred
    from the coordinate data.
    """

    if not isinstance(parameters, MarcusParameters):
        raise TypeError("parameters must be MarcusParameters")
    coordinates = np.asarray(site_coordinates_angstrom, dtype=float)
    driving_forces = np.asarray(step_driving_forces_ev, dtype=float)
    if coordinates.ndim != 2 or coordinates.shape[1] != 3 or coordinates.shape[0] < 2:
        raise ValueError("site coordinates must have shape (n, 3) with n >= 2")
    if not np.all(np.isfinite(coordinates)):
        raise ValueError("site coordinates must be finite")
    if driving_forces.shape != (coordinates.shape[0] - 1,):
        raise ValueError("one driving force is required for each adjacent site pair")
    if not np.all(np.isfinite(driving_forces)):
        raise ValueError("driving forces must be finite")

    count = coordinates.shape[0]
    generator = np.zeros((count, count), dtype=float)
    for source, delta_g in enumerate(driving_forces):
        destination = source + 1
        distance = float(np.linalg.norm(coordinates[destination] - coordinates[source]))
        forward = marcus_hopping_rate(distance, float(delta_g), parameters)
        reverse = marcus_hopping_rate(distance, float(-delta_g), parameters)
        generator[destination, source] = forward
        generator[source, destination] = reverse
        generator[source, source] -= forward
        generator[destination, destination] -= reverse
    return generator


def propagate_population(
    generator: Sequence[Sequence[float]],
    initial_population: Sequence[float],
    sample_times_seconds: Sequence[float],
) -> np.ndarray:
    """Return ensemble site probabilities with shape ``(sites, samples)``."""

    q = np.asarray(generator, dtype=float)
    population = np.asarray(initial_population, dtype=float)
    times = np.asarray(sample_times_seconds, dtype=float)
    if q.ndim != 2 or q.shape[0] != q.shape[1] or q.shape[0] < 2:
        raise ValueError("generator must be a square matrix with at least two sites")
    if not np.all(np.isfinite(q)):
        raise ValueError("generator must be finite")
    if np.any(q - np.diag(np.diag(q)) < -1e-14):
        raise ValueError("generator off-diagonal rates must be nonnegative")
    if not np.allclose(q.sum(axis=0), 0.0, rtol=0.0, atol=1e-10):
        raise ValueError("generator columns must sum to zero")
    if population.shape != (q.shape[0],) or not np.all(np.isfinite(population)):
        raise ValueError("initial population must be a finite vector matching the sites")
    if np.any(population < 0.0) or not math.isclose(
        float(population.sum()), 1.0, rel_tol=0.0, abs_tol=1e-12
    ):
        raise ValueError("initial population must be a probability vector")
    if times.ndim != 1 or times.size == 0 or not np.all(np.isfinite(times)):
        raise ValueError("sample times must be a nonempty finite vector")
    if np.any(times < 0.0) or np.any(np.diff(times) <= 0.0):
        raise ValueError("sample times must be nonnegative and strictly increasing")

    result = np.column_stack([expm(q * float(time)) @ population for time in times])
    if np.any(result < -1e-10) or not np.allclose(
        result.sum(axis=0), 1.0, rtol=0.0, atol=1e-10
    ):
        raise ArithmeticError("matrix exponential failed to preserve probabilities")
    result[result < 0.0] = 0.0
    return result
