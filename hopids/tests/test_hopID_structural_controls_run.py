"""Contracts for the saved-write control and challenge runner."""
import pytest

from markgray.hopID.structural_controls_run import (
    challenge_detail, inspect_read, summarize, transform, wrong_key,
)
from markgray.hopID.structural_protocol import ProtocolConfig
from markgray.hopID.structural_watermark import Atom, AtomKey, Structure


def sample():
    return Structure((
        Atom(AtomKey("A", 1, "CA"), "SER", "C", (0., 0., 0.), True),
        Atom(AtomKey("A", 1, "OG"), "SER", "O", (1., 1., 0.), True),
        Atom(AtomKey("A", 2, "CA"), "GLY", "C", (5., 0., 0.), True),
        Atom(AtomKey("A", 3, "CA"), "GLY", "C", (0., 6., 0.), True),
    ))


@pytest.mark.parametrize("name", ["pdb-3", "cif-3", "cif-2", "cif-1",
                                      "cif-6-rigid", "pdb-to-cif", "cif-to-pdb", "composed"])
def test_exchange_records_geometry_in_source_frame(name):
    original = sample()
    changed, rotation, translation = transform(original, name)
    from markgray.hopID.structural_evaluation import undo_rigid
    scored = undo_rigid(changed, rotation, translation)
    detail = challenge_detail(original, changed, b"test", 1, ProtocolConfig(), scored)
    assert detail["missing_atoms"] == 0
    assert detail["max_displacement"] < .001


def test_key_draws_are_reproducible_and_distinct():
    assert wrong_key(b"test", 41, 0) == wrong_key(b"test", 41, 0)
    assert wrong_key(b"test", 41, 0) != wrong_key(b"test", 41, 1)


def test_negative_summary_uses_all_attempts_and_conditional_bound():
    rows = [dict(protein="p", method="distance", payload="H", control="unmarked-wrong-key",
                 challenge="clean", status="read", target=[1, 0], observed=[None, 0], exact=False),
            dict(protein="p", method="distance", payload="H", control="unmarked-wrong-key",
                 challenge="clean", status="read", target=[1, 0], observed=[1, 0], exact=True)]
    result = summarize(rows)[0]
    assert result["attempts"] == 2
    assert result["unconditional_match"] == .5
    assert result["erasures"] == 1
    assert 0 < result["conditional_key_draw_upper_95"] <= 1


def test_read_failure_is_distinct_from_erasure():
    status, observed = inspect_read(sample(), b"test", "unknown", 1, ProtocolConfig())
    assert status.startswith("unreadable")
    assert observed == (None,)
