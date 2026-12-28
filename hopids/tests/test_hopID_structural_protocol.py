import math
import pytest

from markgray.hopID.structural_watermark import Atom, AtomKey, Structure

from markgray.hopID.structural_protocol import (
    ProtocolConfig, byte_bits, channel_value, channels, distance_descriptor,
    encode_payload, hopping_descriptor, path_measurements, quantize, read_payload,
)


def test_distance_and_single_hop_have_same_bins_and_exponential_sensitivity():
    cfg = ProtocolConfig()
    assert math.exp(-cfg.beta * 0.2) == pytest.approx(0.8025188)
    for distance in (3.02, 4.123, 6.9, 9.03):
        value = distance_descriptor(distance, cfg)
        assert quantize(value, cfg.distance_step).bit in (0, 1)


def test_path_selectivity_is_antisymmetric_and_equal_paths_cancel():
    assert hopping_descriptor((4.0, 5.0), (4.0, 5.0)) == 0.0
    forward = hopping_descriptor((4.0, 5.0), (6.0, 7.0))
    reverse = hopping_descriptor((6.0, 7.0), (4.0, 5.0))
    assert forward > 0
    assert forward == pytest.approx(-reverse)


def test_quantization_erases_boundaries_and_preserves_parity():
    assert quantize(0.5, 1.0).bit is None
    assert quantize(-0.5, 1.0).bit is None
    assert quantize(1.0, 1.0).bit == 1
    assert quantize(-2.0, 1.0).bit == 0


def test_reader_uses_only_identities_and_coordinates_in_any_order():
    atoms = (
        Atom(AtomKey("A", 1, "CA"), "SER", "C", (0., 0., 0.), True),
        Atom(AtomKey("A", 1, "OG"), "SER", "O", (1., 1., 0.), True),
        Atom(AtomKey("A", 2, "CA"), "GLY", "C", (5., 0., 0.), True),
        Atom(AtomKey("A", 3, "CA"), "GLY", "C", (0., 6., 0.), True),
    )
    source = Structure(atoms)
    moved = Structure(tuple(Atom(a.key, a.residue, a.element,
                                 (10. - a.xyz[1], 3. + a.xyz[0], 2. + a.xyz[2]),
                                 a.polymer) for a in reversed(atoms)))
    key = b"public-test-key"
    assert len(channels(source, key)) == 1
    for method in ("distance", "single-hop", "multihop", "edge-summary"):
        assert read_payload(source, key, method, 2) == read_payload(moved, key, method, 2)
        assert read_payload(source, key, method, 2)[1] is None
    channel = channels(source, key)[0]
    measurements = path_measurements(source, channel)
    assert measurements.endpoint_distance == pytest.approx(61 ** 0.5)
    assert measurements.selectivity == pytest.approx(channel_value(source, channel, "multihop"))


def test_byte_order_is_most_significant_first():
    assert byte_bits(b"H") == (0, 1, 0, 0, 1, 0, 0, 0)


def test_noop_write_is_blind_and_unreachable_target_is_reported():
    atoms = (
        Atom(AtomKey("A", 1, "CA"), "SER", "C", (0., 0., 0.), True),
        Atom(AtomKey("A", 1, "OG"), "SER", "O", (1., 1., 0.), True),
        Atom(AtomKey("A", 2, "CA"), "GLY", "C", (5., 0., 0.), True),
        Atom(AtomKey("A", 3, "CA"), "GLY", "C", (0., 6., 0.), True),
    )
    structure = Structure(atoms)
    key = b"test"
    bit = read_payload(structure, key, "distance", 1)[0]
    assert bit in (0, 1)
    result = encode_payload(structure, key, "distance", (bit,), ())
    assert result.reason == "written"
    assert read_payload(result.structure, key, "single-hop", 1) == (bit,)
    failure = encode_payload(structure, key, "distance", (1 - bit,), ())
    assert failure.structure is None
    assert failure.slots[0].reason == "unreachable"
    missing = Structure(tuple(a for a in atoms if a.key.name != "OG"))
    assert read_payload(missing, key, "distance", 1) == (None,)


def test_backbone_policy_excludes_ligand_proximity_and_ignores_chi1():
    atoms = (
        Atom(AtomKey("A", 1, "CA"), "SER", "C", (0., 0., 0.), True),
        Atom(AtomKey("A", 1, "OG"), "SER", "O", (1., 1., 0.), True),
        Atom(AtomKey("A", 2, "CA"), "SER", "C", (20., 0., 0.), True),
        Atom(AtomKey("A", 2, "OG"), "SER", "O", (21., 1., 0.), True),
        Atom(AtomKey("A", 3, "CA"), "GLY", "C", (5., 0., 0.), True),
        Atom(AtomKey("A", 4, "CA"), "GLY", "C", (0., 6., 0.), True),
        Atom(AtomKey("L", 1, "FE"), "HEM", "FE", (0., 0., 3.), False),
    )
    key = b"test"
    policy = "backbone-clearance-v2"
    selected = channels(Structure(atoms), key, policy)
    assert [c.mobile.seq for c in selected] == [2]
    changed = tuple(Atom(a.key, a.residue, a.element,
                         (22., 2., 0.) if a.key.name == "OG" and a.key.seq == 2 else a.xyz,
                         a.polymer) for a in reversed(atoms))
    assert channels(Structure(changed), key, policy) == selected
