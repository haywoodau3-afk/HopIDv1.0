import numpy as np
import pytest

from markgray.hopID.structure_metrics import compare_structure_pair


REFERENCE = np.array(
    [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 0.0, 2.0],
    ]
)


def test_unchanged_structure_pair_has_zero_rmsd_and_identical_contacts():
    result = compare_structure_pair(
        REFERENCE,
        REFERENCE.copy(),
        ca_indices=[0, 1, 2, 3],
        local_indices=[0, 1, 2],
    )

    assert result.matched_atom_count == 5
    assert result.all_atom_rmsd_angstrom == pytest.approx(0.0, abs=1e-12)
    assert result.ca_rmsd_angstrom == pytest.approx(0.0, abs=1e-12)
    assert result.local_rmsd_angstrom == pytest.approx(0.0, abs=1e-12)
    assert result.contact_jaccard == pytest.approx(1.0)


def test_rigid_transform_is_removed_by_ca_superposition():
    rotation = np.array([[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]])
    transformed = REFERENCE @ rotation + np.array([8.0, -3.0, 4.0])
    site_pair = np.array([[1.0, 2.0, 3.0], [13.0, 7.0, 5.0]])

    result = compare_structure_pair(
        REFERENCE,
        transformed,
        ca_indices=[0, 1, 2, 3],
        local_indices=[0, 1, 2],
        reference_site_pair=site_pair,
        model_site_pair=site_pair @ rotation + np.array([8.0, -3.0, 4.0]),
    )

    assert result.all_atom_rmsd_angstrom == pytest.approx(0.0, abs=1e-12)
    assert result.site_distance_change_angstrom == pytest.approx(0.0, abs=1e-12)


def test_missing_sites_are_reported_as_unavailable_and_not_zero():
    result = compare_structure_pair(REFERENCE, REFERENCE.copy())

    assert result.reference_site_distance_angstrom is None
    assert result.model_site_distance_angstrom is None
    assert result.site_distance_change_angstrom is None


def test_rate_ratio_is_absolute_log10_deviation_with_hand_checked_value():
    result = compare_structure_pair(
        REFERENCE,
        REFERENCE.copy(),
        reference_rate_per_second=1.0e6,
        model_rate_per_second=1.0e4,
    )

    assert result.absolute_log10_rate_ratio == pytest.approx(2.0)


def test_invalid_partial_site_pair_and_nonpositive_rates_are_rejected():
    with pytest.raises(ValueError, match="both reference and model site pairs"):
        compare_structure_pair(
            REFERENCE,
            REFERENCE.copy(),
            reference_site_pair=np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]]),
        )
    with pytest.raises(ValueError, match="positive"):
        compare_structure_pair(
            REFERENCE,
            REFERENCE.copy(),
            reference_rate_per_second=0.0,
            model_rate_per_second=1.0,
        )
