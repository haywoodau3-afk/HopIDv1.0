"""Matched-coordinate fidelity metrics for paired protein structures."""

from __future__ import annotations

from dataclasses import dataclass
import math
from collections.abc import Sequence

import numpy as np


@dataclass(frozen=True)
class StructurePairMetrics:
    """Metrics computed after a least-squares rigid alignment."""

    matched_atom_count: int
    all_atom_rmsd_angstrom: float
    ca_rmsd_angstrom: float | None
    local_rmsd_angstrom: float | None
    contact_jaccard: float | None
    reference_site_distance_angstrom: float | None
    model_site_distance_angstrom: float | None
    site_distance_change_angstrom: float | None
    reference_coordination_angle_degrees: float | None
    model_coordination_angle_degrees: float | None
    absolute_log10_rate_ratio: float | None
    reference_relaxation_seconds: float | None
    model_relaxation_seconds: float | None


def _coordinates(value: Sequence[Sequence[float]], name: str) -> np.ndarray:
    result = np.asarray(value, dtype=float)
    if result.ndim != 2 or result.shape[1] != 3 or result.shape[0] == 0:
        raise ValueError(f"{name} must have shape (n, 3) with n > 0")
    if not np.all(np.isfinite(result)):
        raise ValueError(f"{name} must contain finite coordinates")
    return result


def _indices(value: Sequence[int] | None, size: int, name: str) -> np.ndarray | None:
    if value is None:
        return None
    result = np.asarray(value, dtype=int)
    if result.ndim != 1 or result.size == 0:
        raise ValueError(f"{name} must be a nonempty one-dimensional index list")
    if np.any(result < 0) or np.any(result >= size) or len(set(result.tolist())) != result.size:
        raise ValueError(f"{name} contains invalid or duplicate indices")
    return result


def _kabsch(moving: np.ndarray, fixed: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    moving_center = moving.mean(axis=0)
    fixed_center = fixed.mean(axis=0)
    covariance = (moving - moving_center).T @ (fixed - fixed_center)
    left, _, right_transpose = np.linalg.svd(covariance)
    correction = np.eye(3)
    correction[-1, -1] = 1.0 if np.linalg.det(left @ right_transpose) >= 0.0 else -1.0
    rotation = left @ correction @ right_transpose
    translation = fixed_center - moving_center @ rotation
    return rotation, translation


def _rmsd(first: np.ndarray, second: np.ndarray) -> float:
    return float(np.sqrt(np.mean(np.sum((first - second) ** 2, axis=1))))


def _contact_set(ca_coordinates: np.ndarray, cutoff_angstrom: float) -> set[tuple[int, int]]:
    contacts: set[tuple[int, int]] = set()
    for first in range(ca_coordinates.shape[0]):
        for second in range(first + 4, ca_coordinates.shape[0]):
            if float(np.linalg.norm(ca_coordinates[first] - ca_coordinates[second])) <= cutoff_angstrom:
                contacts.add((first, second))
    return contacts


def _contact_jaccard(first: set[tuple[int, int]], second: set[tuple[int, int]]) -> float:
    union = first | second
    if not union:
        return 1.0
    return len(first & second) / len(union)


def _site_pair(value: Sequence[Sequence[float]] | None, name: str) -> np.ndarray | None:
    if value is None:
        return None
    result = np.asarray(value, dtype=float)
    if result.shape != (2, 3) or not np.all(np.isfinite(result)):
        raise ValueError(f"{name} must have shape (2, 3) with finite coordinates")
    return result


def _angle(value: Sequence[Sequence[float]] | None, name: str) -> float | None:
    if value is None:
        return None
    coordinates = np.asarray(value, dtype=float)
    if coordinates.shape != (3, 3) or not np.all(np.isfinite(coordinates)):
        raise ValueError(f"{name} must contain three finite 3D points")
    first = coordinates[0] - coordinates[1]
    second = coordinates[2] - coordinates[1]
    norm_product = float(np.linalg.norm(first) * np.linalg.norm(second))
    if norm_product == 0.0:
        raise ValueError(f"{name} cannot contain coincident angle vertices")
    cosine = float(np.dot(first, second) / norm_product)
    return math.degrees(math.acos(max(-1.0, min(1.0, cosine))))


def _relaxation_time(value: tuple[float, float] | None, name: str) -> float | None:
    if value is None:
        return None
    if len(value) != 2:
        raise ValueError(f"{name} must contain forward and reverse rates")
    forward, reverse = value
    if any(not math.isfinite(rate) or rate < 0.0 for rate in value) or forward + reverse <= 0.0:
        raise ValueError(f"{name} rates must be finite, nonnegative and not both zero")
    return 1.0 / (forward + reverse)


def compare_structure_pair(
    reference_coordinates: Sequence[Sequence[float]],
    model_coordinates: Sequence[Sequence[float]],
    *,
    ca_indices: Sequence[int] | None = None,
    local_indices: Sequence[int] | None = None,
    reference_site_pair: Sequence[Sequence[float]] | None = None,
    model_site_pair: Sequence[Sequence[float]] | None = None,
    reference_coordination_triplet: Sequence[Sequence[float]] | None = None,
    model_coordination_triplet: Sequence[Sequence[float]] | None = None,
    reference_rate_per_second: float | None = None,
    model_rate_per_second: float | None = None,
    reference_rates_per_second: tuple[float, float] | None = None,
    model_rates_per_second: tuple[float, float] | None = None,
    contact_cutoff_angstrom: float = 8.0,
) -> StructurePairMetrics:
    """Compare already-matched coordinates after Cα (or all-atom) alignment.

    Coordinate arrays must share one atom order and residue mapping. Missing
    sites are represented by ``None`` in both structures, never by zero.
    Contacts are Cα pairs within the configured distance, excluding sequence
    separations of three or fewer matched residues.
    """

    reference = _coordinates(reference_coordinates, "reference_coordinates")
    model = _coordinates(model_coordinates, "model_coordinates")
    if reference.shape != model.shape:
        raise ValueError("reference and model coordinate arrays must have the same shape")
    if not math.isfinite(contact_cutoff_angstrom) or contact_cutoff_angstrom <= 0.0:
        raise ValueError("contact cutoff must be finite and positive")

    ca = _indices(ca_indices, reference.shape[0], "ca_indices")
    local = _indices(local_indices, reference.shape[0], "local_indices")
    alignment_indices = ca if ca is not None else np.arange(reference.shape[0])
    if alignment_indices.size < 3:
        raise ValueError("at least three matched points are required for rigid alignment")
    rotation, translation = _kabsch(model[alignment_indices], reference[alignment_indices])
    aligned = model @ rotation + translation

    ca_rmsd = _rmsd(reference[ca], aligned[ca]) if ca is not None else None
    local_rmsd = _rmsd(reference[local], aligned[local]) if local is not None else None
    contact_similarity = None
    if ca is not None:
        reference_contacts = _contact_set(reference[ca], contact_cutoff_angstrom)
        model_contacts = _contact_set(aligned[ca], contact_cutoff_angstrom)
        contact_similarity = _contact_jaccard(reference_contacts, model_contacts)

    reference_site = _site_pair(reference_site_pair, "reference_site_pair")
    model_site = _site_pair(model_site_pair, "model_site_pair")
    if (reference_site is None) != (model_site is None):
        raise ValueError("both reference and model site pairs must be provided together")
    reference_distance = model_distance = site_change = None
    if reference_site is not None and model_site is not None:
        reference_distance = float(np.linalg.norm(reference_site[0] - reference_site[1]))
        aligned_model_site = model_site @ rotation + translation
        model_distance = float(np.linalg.norm(aligned_model_site[0] - aligned_model_site[1]))
        site_change = model_distance - reference_distance

    reference_angle = _angle(reference_coordination_triplet, "reference_coordination_triplet")
    model_angle = _angle(model_coordination_triplet, "model_coordination_triplet")
    if (reference_angle is None) != (model_angle is None):
        raise ValueError("both reference and model coordination triplets must be provided together")

    if (reference_rate_per_second is None) != (model_rate_per_second is None):
        raise ValueError("both reference and model rates must be provided together")
    absolute_log_ratio = None
    if reference_rate_per_second is not None and model_rate_per_second is not None:
        if any(
            not math.isfinite(rate) or rate <= 0.0
            for rate in (reference_rate_per_second, model_rate_per_second)
        ):
            raise ValueError("reference and model rates must be finite and positive")
        absolute_log_ratio = abs(
            math.log10(model_rate_per_second) - math.log10(reference_rate_per_second)
        )

    reference_relaxation = _relaxation_time(reference_rates_per_second, "reference_rates_per_second")
    model_relaxation = _relaxation_time(model_rates_per_second, "model_rates_per_second")
    return StructurePairMetrics(
        matched_atom_count=int(reference.shape[0]),
        all_atom_rmsd_angstrom=_rmsd(reference, aligned),
        ca_rmsd_angstrom=ca_rmsd,
        local_rmsd_angstrom=local_rmsd,
        contact_jaccard=contact_similarity,
        reference_site_distance_angstrom=reference_distance,
        model_site_distance_angstrom=model_distance,
        site_distance_change_angstrom=site_change,
        reference_coordination_angle_degrees=reference_angle,
        model_coordination_angle_degrees=model_angle,
        absolute_log10_rate_ratio=absolute_log_ratio,
        reference_relaxation_seconds=reference_relaxation,
        model_relaxation_seconds=model_relaxation,
    )
