import pytest

from run_e8 import decode_sidecar_stream, encode_sidecar_stream
from markgray.hopID.watermark import IntegrityError


def test_synthetic_fixture_sidecar_stream_round_trips_without_study_structure():
    host = b"fixture-only host bytes\n"
    coordinates = [[0.0, 0.0, 0.0], [5.0, 0.0, 0.0]]
    key = b"fixture-hmac-key-material-32bytes"
    expected = "01001101"
    records = encode_sidecar_stream(expected, host, coordinates, hmac_key=key)
    assert len(records) == len(expected)
    assert decode_sidecar_stream(records, host, coordinates, hmac_key=key) == expected


def test_synthetic_fixture_rejects_wrong_key_and_host():
    host = b"fixture-only host bytes\n"
    coordinates = [[0.0, 0.0, 0.0], [5.0, 0.0, 0.0]]
    records = encode_sidecar_stream("0101", host, coordinates, hmac_key=b"a" * 32)
    with pytest.raises(IntegrityError):
        decode_sidecar_stream(records, host, coordinates, hmac_key=b"b" * 32)
    with pytest.raises(IntegrityError):
        decode_sidecar_stream(records, host + b"changed", coordinates, hmac_key=b"a" * 32)


def test_synthetic_fixture_marks_missing_record_as_erasure():
    host = b"fixture-only host bytes\n"
    coordinates = [[0.0, 0.0, 0.0], [5.0, 0.0, 0.0]]
    records = encode_sidecar_stream("0101", host, coordinates, hmac_key=b"c" * 32)
    dropped = [None, *records[1:]]
    decoded = decode_sidecar_stream(dropped, host, coordinates, hmac_key=b"c" * 32, allow_erasures=True)
    assert decoded == "?101"
