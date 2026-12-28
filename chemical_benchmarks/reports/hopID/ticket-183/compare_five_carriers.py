"""Run a five-arm authenticated carrier comparison on one synthetic task."""

from __future__ import annotations

import csv
from pathlib import Path
import statistics
import sys
from time import perf_counter_ns

import numpy as np

from markgray.hopID.et_static_carrier import (
    ETDescriptor,
    decode_static_et_companion,
    encode_static_et_companion,
)
from markgray.hopID.kinetic_carrier import (
    KineticParameters,
    decode_compact_kinetic_record,
    decode_trace_companion,
    encode_compact_kinetic_record,
    encode_trace_companion,
    reconstruct_compact_response,
)
from markgray.hopID.kinetics import asymmetric_two_state_occupancy


ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "reports/hopID/ticket-153"))
from static_carrier import decode_static_companion, encode_static_companion  # noqa: E402


def main() -> None:
    host = (ROOT / "reports/hopID/ticket-169/structures/1jzf.cif").read_bytes()
    frame = b"matched-demo; message=1; p0=0.2; distance=16.596678A"
    message_id = "five-carrier-matched-demo"
    key = b"paper-i-demonstration-key-32bytes"
    parameters = KineticParameters(0.2, 2.345678, 4.567891)
    descriptor = ETDescriptor(16.596678, 2.345678, 4.567891)
    physical_times = np.linspace(0.0, 3.0, 50)
    physical_trace = asymmetric_two_state_occupancy(
        parameters.initial_probability_state1,
        parameters.forward_rate_per_second,
        parameters.reverse_rate_per_second,
        physical_times,
    )
    equilibrium = parameters.forward_rate_per_second / (
        parameters.forward_rate_per_second + parameters.reverse_rate_per_second
    )
    normalized_times = np.linspace(0.0, 4.0, 50)
    normalized_trace = asymmetric_two_state_occupancy(
        parameters.initial_probability_state1,
        equilibrium,
        1.0 - equilibrium,
        normalized_times,
    )

    encoders = {
        "A_message_only": lambda: encode_static_companion(frame, host, message_id, key),
        "B_static_ET": lambda: encode_static_et_companion(frame, host, message_id, descriptor, key),
        "C_physical_trace": lambda: encode_trace_companion(
            frame, host, message_id, physical_times, physical_trace, key
        ),
        "D_normalized_trace": lambda: encode_trace_companion(
            frame,
            host,
            message_id,
            normalized_times,
            normalized_trace,
            key,
            time_basis="normalized_total_rate",
        ),
        "E_compact_parameters": lambda: encode_compact_kinetic_record(
            frame, host, message_id, parameters, key
        ),
    }
    wires = {arm: encoder() for arm, encoder in encoders.items()}
    decoders = {
        "A_message_only": lambda wire: decode_static_companion(wire, host, key),
        "B_static_ET": lambda wire: decode_static_et_companion(wire, host, key),
        "C_physical_trace": lambda wire: decode_trace_companion(wire, host, key),
        "D_normalized_trace": lambda wire: decode_trace_companion(wire, host, key),
        "E_compact_parameters": lambda wire: decode_compact_kinetic_record(wire, host, key),
    }
    decoded = {arm: decoders[arm](wire) for arm, wire in wires.items()}
    message_ok = {
        "A_message_only": decoded["A_message_only"] == frame,
        **{
            arm: item.frame == frame and item.message_id == message_id
            for arm, item in decoded.items()
            if arm != "A_message_only"
        },
    }
    host_binding_ok = True
    decoded_descriptor = decoded["B_static_ET"].descriptor
    descriptor_ok = (
        abs(decoded_descriptor.distance_angstrom - descriptor.distance_angstrom) < 5e-5
        and abs(decoded_descriptor.forward_rate_per_second - descriptor.forward_rate_per_second)
        <= 5e-6 * max(1.0, abs(descriptor.forward_rate_per_second))
        and abs(decoded_descriptor.reverse_rate_per_second - descriptor.reverse_rate_per_second)
        <= 5e-6 * max(1.0, abs(descriptor.reverse_rate_per_second))
    )
    physical_trace_ok = (
        decoded["C_physical_trace"].time_basis == "physical_seconds"
        and np.max(np.abs(decoded["C_physical_trace"].occupancy_state1 - physical_trace)) < 1e-6
    )
    normalized_trace_ok = (
        decoded["D_normalized_trace"].time_basis == "normalized_total_rate"
        and np.max(np.abs(decoded["D_normalized_trace"].occupancy_state1 - normalized_trace)) < 1e-6
    )
    compact_response = reconstruct_compact_response(decoded["E_compact_parameters"], physical_times)
    compact_response_ok = np.max(np.abs(compact_response - physical_trace)) < 1e-5
    success = {
        "A_message_only": message_ok["A_message_only"] and host_binding_ok,
        "B_static_ET": message_ok["B_static_ET"] and host_binding_ok and descriptor_ok,
        "C_physical_trace": message_ok["C_physical_trace"] and host_binding_ok and physical_trace_ok,
        "D_normalized_trace": message_ok["D_normalized_trace"] and host_binding_ok and normalized_trace_ok,
        "E_compact_parameters": message_ok["E_compact_parameters"] and host_binding_ok and compact_response_ok,
    }
    chemical_fields = {
        "A_message_only": "no explicit ET fields",
        "B_static_ET": "distance and assumed directional rates explicit",
        "C_physical_trace": "sampled response; parameters require fitting",
        "D_normalized_trace": "equilibrium and rate ratio; no absolute scale",
        "E_compact_parameters": "initial occupancy and directional rates; distance is in host/frame",
    }
    scale = {
        "A_message_only": "not stored",
        "B_static_ET": "explicit assumed rates",
        "C_physical_trace": "recoverable by physical-time model fit",
        "D_normalized_trace": "not identifiable",
        "E_compact_parameters": "explicit assumed rates",
    }
    timing: dict[str, tuple[float, float]] = {}
    repetitions = 500
    for arm, encoder in encoders.items():
        encode_ms = []
        decode_ms = []
        for _ in range(repetitions):
            start = perf_counter_ns()
            encoder()
            encode_ms.append((perf_counter_ns() - start) / 1e6)
            start = perf_counter_ns()
            decoders[arm](wires[arm])
            decode_ms.append((perf_counter_ns() - start) / 1e6)
        timing[arm] = (statistics.median(encode_ms), statistics.median(decode_ms))

    rows = []
    for arm, wire in wires.items():
        enc_ms, dec_ms = timing[arm]
        rows.append(
            {
                "arm": arm,
                "record_bytes": len(wire),
                "message_recovered": message_ok[arm],
                "host_identity_authenticated": host_binding_ok,
                "task_success": success[arm],
                "chemical_fields": chemical_fields[arm],
                "absolute_rate_scale": scale[arm],
                "median_encode_ms": enc_ms,
                "median_decode_ms": dec_ms,
                "repetitions": repetitions,
                "host_sha256": __import__("hashlib").sha256(host).hexdigest(),
                "input_precision_significant_digits": 6,
            }
        )
    output = Path(__file__).with_name("carrier-arms.csv")
    with output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(output)


if __name__ == "__main__":
    main()
