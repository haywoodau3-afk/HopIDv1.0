import pytest

from static_carrier import decode_static_companion, encode_static_companion


def test_static_companion_recovers_exact_public_fixture_frame():
    host = b"fixture-only host"
    frame = b"fixture encrypted frame bytes"
    key = b"fixture key material" * 2
    wire = encode_static_companion(frame, host, "fixture-message", key)
    assert decode_static_companion(wire, host, key) == frame


def test_static_companion_rejects_wrong_key_and_mismatched_host():
    host = b"fixture-only host"
    frame = b"fixture encrypted frame bytes"
    key = b"k" * 32
    wire = encode_static_companion(frame, host, "fixture-message", key)
    with pytest.raises(ValueError):
        decode_static_companion(wire, host, b"x" * 32)
    with pytest.raises(ValueError):
        decode_static_companion(wire, host + b"changed", key)


def test_static_companion_rejects_a_missing_frame():
    host = b"fixture-only host"
    key = b"q" * 32
    wire = encode_static_companion(b"fixture frame", host, "fixture-message", key)
    with pytest.raises(ValueError):
        decode_static_companion(wire.replace(b"fixture frame".hex().encode(), b""), host, key)
