import json

import pytest

from markgray.hopID.source_record import decode_source_record, encode_source_record


KEY = b"hopID-source-record-test-key"
SOURCE = b"prediction CIF bytes"
REFERENCE = b"experimental reference CIF bytes"


def test_source_record_roundtrip_binds_files_provenance_and_unavailable_fields():
    wire = encode_source_record(
        b"pair-id:AF-P00004-1HRC",
        SOURCE,
        "AF-P00004-F1",
        "v6",
        REFERENCE,
        "1HRC",
        "paper-i-reference-check",
        {"ca_rmsd_angstrom": 0.35, "cofactor_geometry": None},
        {"forward_rate_per_second": None, "reason": "protein-only model"},
        KEY,
    )

    decoded = decode_source_record(wire, SOURCE, REFERENCE, KEY)

    assert decoded.source_id == "AF-P00004-F1"
    assert decoded.source_version == "v6"
    assert decoded.reference_id == "1HRC"
    assert decoded.frame == b"pair-id:AF-P00004-1HRC"
    assert decoded.descriptors["ca_rmsd_angstrom"] == 0.35
    assert decoded.descriptors["cofactor_geometry"] is None
    assert decoded.model_parameters["forward_rate_per_second"] is None


def test_source_record_rejects_different_source_or_reference_bytes():
    wire = encode_source_record(
        b"payload", SOURCE, "AF-P00004-F1", "v6", REFERENCE, "1HRC", "message", {}, {}, KEY
    )

    with pytest.raises(ValueError, match="source file mismatch"):
        decode_source_record(wire, SOURCE + b" changed", REFERENCE, KEY)
    with pytest.raises(ValueError, match="reference file mismatch"):
        decode_source_record(wire, SOURCE, REFERENCE + b" changed", KEY)


def test_source_record_rejects_tampering_and_bad_keys():
    wire = encode_source_record(
        b"payload", SOURCE, "AF-P00004-F1", "v6", REFERENCE, "1HRC", "message", {}, {}, KEY
    )
    record = json.loads(wire)
    record["reference_id"] = "1XYZ"

    with pytest.raises(ValueError, match="authentication failed"):
        decode_source_record(json.dumps(record).encode(), SOURCE, REFERENCE, KEY)
    with pytest.raises(ValueError, match="at least 16 bytes"):
        encode_source_record(b"payload", SOURCE, "AF", "v6", REFERENCE, "1HRC", "id", {}, {}, b"short")


def test_source_record_rejects_nonfinite_metadata():
    with pytest.raises(ValueError, match="finite JSON values"):
        encode_source_record(
            b"payload", SOURCE, "AF-P00004-F1", "v6", REFERENCE, "1HRC", "message",
            {"invalid": float("nan")}, {}, KEY,
        )
