import json

import pytest

from markgray.hopID.et_static_carrier import ETDescriptor, decode_static_et_companion, encode_static_et_companion


KEY = b"test static ET key material"
HOST = b"coordinate fixture"
FRAME = b"hopID-frame"


def test_static_et_record_authenticates_message_and_descriptors_at_declared_precision():
    descriptor = ETDescriptor(
        distance_angstrom=16.596678,
        forward_rate_per_second=3.0e6,
        reverse_rate_per_second=1.25e4,
    )
    wire = encode_static_et_companion(FRAME, HOST, "paper-i-case", descriptor, KEY)

    decoded = decode_static_et_companion(wire, HOST, KEY)

    assert decoded.frame == FRAME
    assert decoded.message_id == "paper-i-case"
    assert decoded.descriptor.distance_angstrom == pytest.approx(16.5967)
    assert decoded.descriptor.forward_rate_per_second == pytest.approx(3.0e6)
    assert decoded.descriptor.reverse_rate_per_second == pytest.approx(1.25e4)


def test_unknown_reverse_rate_round_trips_as_unavailable():
    wire = encode_static_et_companion(
        FRAME, HOST, "paper-i-case", ETDescriptor(16.596678, 3.0e6, None), KEY
    )

    decoded = decode_static_et_companion(wire, HOST, KEY)

    assert decoded.descriptor.reverse_rate_per_second is None


def test_static_et_record_rejects_coordinate_substitution_and_bad_authentication():
    wire = encode_static_et_companion(
        FRAME, HOST, "paper-i-case", ETDescriptor(16.6, 3.0e6, 1.0e4), KEY
    )
    with pytest.raises(ValueError, match="host mismatch"):
        decode_static_et_companion(wire, b"other coordinates", KEY)
    record = json.loads(wire)
    record["descriptor"]["forward_rate_per_second"] = "3000001"
    corrupted = json.dumps(record, sort_keys=True, separators=(",", ":")).encode() + b"\n"
    with pytest.raises(ValueError, match="authentication failed"):
        decode_static_et_companion(corrupted, HOST, KEY)


def test_static_et_record_rejects_invalid_descriptors():
    with pytest.raises(ValueError, match="distance"):
        ETDescriptor(0.0, 1.0, 1.0)
    with pytest.raises(ValueError, match="rates"):
        ETDescriptor(16.0, 0.0, 0.0)
    with pytest.raises(ValueError, match="finite"):
        ETDescriptor(16.0, float("nan"), 1.0)
