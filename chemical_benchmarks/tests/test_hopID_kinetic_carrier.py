import json

import numpy as np
import pytest

from markgray.hopID.kinetic_carrier import (
    KineticParameters,
    decode_compact_kinetic_record,
    decode_trace_companion,
    encode_compact_kinetic_record,
    encode_trace_companion,
    reconstruct_compact_response,
)


KEY = b"test kinetic carrier key material"
HOST = b"reference coordinates"
FRAME = b"kinetic-frame"
TIMES = np.array([0.0, 0.1, 0.3, 1.0, 3.0])
PARAMETERS = KineticParameters(0.2, 2.345678, 4.567891)


def test_compact_parameters_reconstruct_response_and_recover_message():
    wire = encode_compact_kinetic_record(FRAME, HOST, "case-1", PARAMETERS, KEY)
    decoded = decode_compact_kinetic_record(wire, HOST, KEY)
    response = reconstruct_compact_response(decoded, TIMES)

    assert decoded.frame == FRAME
    assert decoded.message_id == "case-1"
    assert decoded.parameters.initial_probability_state1 == pytest.approx(0.2)
    assert decoded.parameters.forward_rate_per_second == pytest.approx(2.34568)
    assert decoded.parameters.reverse_rate_per_second == pytest.approx(4.56789)
    assert response.shape == TIMES.shape
    assert response[0] == pytest.approx(0.2)


def test_trace_record_recovers_the_same_message_times_and_occupancies():
    occupancy = np.array([0.2, 0.251, 0.28, 0.30, 0.30])
    wire = encode_trace_companion(FRAME, HOST, "case-1", TIMES, occupancy, KEY)
    decoded = decode_trace_companion(wire, HOST, KEY)

    assert decoded.frame == FRAME
    assert decoded.message_id == "case-1"
    np.testing.assert_allclose(decoded.sample_clock_values, TIMES, atol=1e-6)
    np.testing.assert_allclose(decoded.occupancy_state1, occupancy, atol=1e-6)
    assert decoded.time_basis == "physical_seconds"


def test_both_carriers_reject_coordinate_substitution_and_tampering():
    parameter_wire = encode_compact_kinetic_record(FRAME, HOST, "case-1", PARAMETERS, KEY)
    trace_wire = encode_trace_companion(FRAME, HOST, "case-1", TIMES, np.linspace(0.2, 0.3, 5), KEY)
    with pytest.raises(ValueError, match="host mismatch"):
        decode_compact_kinetic_record(parameter_wire, b"other host", KEY)
    with pytest.raises(ValueError, match="host mismatch"):
        decode_trace_companion(trace_wire, b"other host", KEY)
    record = json.loads(trace_wire)
    record["occupancy_state1"][0] = "0.3"
    corrupted = json.dumps(record, sort_keys=True, separators=(",", ":")).encode() + b"\n"
    with pytest.raises(ValueError, match="authentication failed"):
        decode_trace_companion(corrupted, HOST, KEY)


def test_parameter_validation_rejects_nonidentifiable_or_invalid_states():
    with pytest.raises(ValueError, match="probability"):
        KineticParameters(1.1, 1.0, 1.0)
    with pytest.raises(ValueError, match="rates"):
        KineticParameters(0.5, 0.0, 0.0)
    with pytest.raises(ValueError, match="strictly increasing"):
        encode_trace_companion(FRAME, HOST, "case-1", [0.0, 1.0, 1.0], [0.1, 0.2, 0.3], KEY)
