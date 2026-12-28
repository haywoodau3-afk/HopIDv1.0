"""Public evaluation contracts for the HopID-S coordinate study."""
import json
import zipfile

import numpy as np
import pytest

from markgray.hopID.structural_evaluation import (
    Trial, summarize_trials, noise_coordinates, rigid_coordinates,
    matched_contrast, write_evidence_archive, verify_evidence_archive,
)


def test_summary_counts_failed_writes_and_erasures():
    rows = [
        Trial("p", "distance", "clean", (1, 0), (1, 0), True),
        Trial("p", "distance", "clean", (1, 0), (1, None), True),
        Trial("p", "distance", "clean", (1, 0), (), False),
    ]
    row = summarize_trials(rows)[0]
    assert row["attempts"] == 3
    assert row["written"] == 2
    assert row["exact"] == 1
    assert row["unconditional_exact"] == pytest.approx(1 / 3)
    assert row["written_exact"] == pytest.approx(1 / 2)
    assert row["readable_exact"] == 1
    assert row["erasures"] == 1


def test_noise_and_rigid_transforms_are_reproducible():
    xyz = np.array([[0., 0., 0.], [1., 0., 0.], [0., 2., 0.]])
    assert np.array_equal(noise_coordinates(xyz, 0, 10), xyz)
    assert np.array_equal(noise_coordinates(xyz, .1, 10), noise_coordinates(xyz, .1, 10))
    moved, rotation, translation = rigid_coordinates(xyz, 42)
    assert np.linalg.det(rotation) == pytest.approx(1)
    assert np.allclose((moved - translation) @ rotation.T, xyz)


def test_matched_contrast_excludes_outside_distortion_tolerance():
    left = [{"pair": "a", "rmsd": .10, "exact": True}, {"pair": "b", "rmsd": .01, "exact": True}]
    right = [{"pair": "a", "rmsd": .11, "exact": False}, {"pair": "b", "rmsd": .10, "exact": True}]
    result = matched_contrast(left, right, rmsd_tolerance=.02)
    assert result["matched"] == 1
    assert result["unmatched"] == 1
    assert result["difference"] == 1


def test_archive_verifies_and_detects_tampering(tmp_path):
    archive = tmp_path / "evidence.zip"
    write_evidence_archive(archive, {"trials.json": b"[]", "protocol.json": b"{}"})
    assert verify_evidence_archive(archive)["files"] == 2
    damaged = tmp_path / "damaged.zip"
    with zipfile.ZipFile(archive) as source, zipfile.ZipFile(damaged, "w") as out:
        for item in source.infolist():
            out.writestr(item.filename, b"tampered" if item.filename == "trials.json" else source.read(item))
    with pytest.raises(ValueError):
        verify_evidence_archive(damaged)


def test_zero_match_bound_and_crossing_are_explicit():
    from markgray.hopID.structural_evaluation import binomial_upper, zero_match_budget, first_crossing
    assert zero_match_budget(.01) == 299
    assert binomial_upper(0, 299) <= .01
    assert binomial_upper(0, 0) is None
    assert first_crossing([(0., 1.), (.1, .9), (.2, .4)], .8) == {
        "lower": .1, "upper": .2, "status": "observed"}
    assert first_crossing([(0., 1.)], .8)["upper"] is None


def test_archive_rejects_path_traversal(tmp_path):
    with pytest.raises(ValueError):
        write_evidence_archive(tmp_path / "unsafe.zip", {"../outside": b"x"})


def test_replay_uses_clean_extraction_and_checks_aggregates(tmp_path):
    from markgray.hopID.structural_evaluation import replay_archive
    archive = tmp_path / "replay.zip"
    write_evidence_archive(archive, {"rows.json": b"[1, 2]", "aggregates.json": b'{"sum": 3}'})
    def replay(root):
        return {"sum": sum(json.loads((root / "rows.json").read_text()))}
    assert replay_archive(archive, replay)["replay"] == "matched"
    with pytest.raises(ValueError, match="aggregates"):
        replay_archive(archive, lambda _: {"sum": 4})


@pytest.mark.parametrize("format", ["pdb", "cif"])
def test_coordinate_exchange_preserves_identity_without_metadata(tmp_path, format):
    from markgray.hopID.structural_watermark import Atom, AtomKey, Structure
    from markgray.hopID.structural_evaluation import exchange, undo_rigid, displacement
    structure = Structure((
        Atom(AtomKey("A", 2, "CA"), "SER", "C", (1., 2., 3.), True),
        Atom(AtomKey("A", 2, "OG"), "SER", "O", (2., 3., 4.), True),
        Atom(AtomKey("A", 9, "FE", "B"), "HEM", "FE", (3., 4., 5.), False),
    ))
    result, rotation, translation = exchange(structure, tmp_path, format,
                                              order_seed=17, rigid_seed=42)
    scored = undo_rigid(result, rotation, translation)
    assert displacement(structure, scored)["max_displacement"] < .001
    assert {a.key: a.polymer for a in result.atoms} == {a.key: a.polymer for a in structure.atoms}
    assert "REMARK" not in (tmp_path / ("coordinates." + format)).read_text()


def test_control_schedule_and_challenge_read_only_coordinates():
    from markgray.hopID.structural_watermark import Atom, AtomKey, Structure
    from markgray.hopID.structural_evaluation import control_trials, evaluate_challenge, gaussian_challenge
    atoms = (
        Atom(AtomKey("A", 1, "CA"), "SER", "C", (0., 0., 0.), True),
        Atom(AtomKey("A", 1, "OG"), "SER", "O", (1., 1., 0.), True),
        Atom(AtomKey("A", 2, "CA"), "GLY", "C", (5., 0., 0.), True),
        Atom(AtomKey("A", 3, "CA"), "GLY", "C", (0., 6., 0.), True),
    )
    s = Structure(atoms)
    trials = control_trials("test", "distance", s, s, s, b"key", (0,), (1,), 3, 12)
    assert len(trials) == 11
    assert sum(t.control == "marked-wrong-key" for t in trials) == 3
    perturbed = gaussian_challenge(s, .1, 23)
    trial, diagnostics = evaluate_challenge("test", "distance", (0,), s, perturbed, b"key", "noise")
    assert len(trial.observed) == 1
    assert diagnostics["missing_atoms"] == 0
    assert diagnostics["rmsd"] > 0


def test_repacking_never_moves_protected_atoms():
    from markgray.hopID.structural_watermark import Atom, AtomKey, Structure
    from markgray.hopID.structural_evaluation import steric_repack
    s = Structure(tuple(Atom(AtomKey("A", 1, name), "SER", name[0], xyz, True)
        for name, xyz in {"N": (-1., 1., 0.), "CA": (0., 0., 0.), "C": (0., -1., 0.),
                          "CB": (1.5, 0., 0.), "OG": (2., 1., 1.)}.items()))
    result, counts = steric_repack(s, {("A", 1, "")})
    assert result == s
    assert counts["protected"] == 1
    assert counts["changed"] == 0
