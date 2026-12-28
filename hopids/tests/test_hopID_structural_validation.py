import hashlib
import pytest

from markgray.hopID.structural_validation import (
    System, freeze, related, reserve, summarize_groups, verify_freeze,
)


def system(name, group, sequence):
    return System(name, group, sequence, hashlib.sha256(name.encode()).hexdigest())


def test_reservation_excludes_related_groups_and_is_order_independent():
    old = system("old", "old-family", "ACDEFGHIKLMNPQRSTVWY")
    duplicate = system("duplicate", "other-label", "ACDEFGHIKLMNPQRSTVWY")
    new = system("new", "new-family", "WWWWWWWWWWWWWWWWWWWW")
    first = reserve([duplicate, new], [old], "seed")
    assert first == reserve([new, duplicate], [old], "seed")
    assert [s["accession"] for s in first["roster"]] == ["new"]
    assert first["shortfall"] == 3
    assert related(old.sequence, duplicate.sequence)


def test_freeze_detects_changed_files_and_incomplete_roster(tmp_path):
    path = tmp_path / "protocol"
    path.write_text("v1")
    roster = reserve([system("new", "family", "WWWW")], [], "seed", count=1)
    record = freeze({"version": 1}, [path], roster["commitment"])
    release = "2099-01-01T00:00:00+00:00"
    verify_freeze(record, roster, release)
    path.write_text("v2")
    with pytest.raises(ValueError, match="changed"):
        verify_freeze(record, roster, release)
    path.write_text("v1")
    with pytest.raises(ValueError, match="incomplete"):
        verify_freeze(record, {**roster, "shortfall": 1}, release)


def test_group_denominators_include_capacity_failures():
    result = summarize_groups([
        {"group": "a", "written": True, "exact": True},
        {"group": "b", "written": False, "exact": False},
    ])
    assert result["end_to_end"] == 0.5
    assert result["conditional_recovery"] == 1
    with pytest.raises(ValueError):
        summarize_groups([{"group": "a", "written": False, "exact": True}])


def test_sequence_screen_retains_long_alignment_when_local_scores_tie():
    assert related("A" * 40 + "C" * 60, "A" * 40 + "C" * 20 + "D" * 40)
