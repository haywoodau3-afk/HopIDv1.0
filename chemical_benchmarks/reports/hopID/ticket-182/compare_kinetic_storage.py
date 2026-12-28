"""Compare compact two-state parameters with authenticated sampled traces."""

from __future__ import annotations

import csv
from pathlib import Path
import statistics
from time import perf_counter_ns

import numpy as np
from scipy.optimize import curve_fit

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
HOST = (ROOT / "reports/hopID/ticket-169/structures/1jzf.cif").read_bytes()
FRAME = b"paper-I-demo-frame: message=redox-pair; claim=coordinate-associated"
MESSAGE_ID = "kinetic-storage-demo"
KEY = b"paper-i-demonstration-key-32bytes"
TRUE = KineticParameters(0.2, 2.345678, 4.567891)


def fit_trace(times: np.ndarray, occupancy: np.ndarray) -> np.ndarray:
    def model(t: np.ndarray, p0: float, forward: float, reverse: float) -> np.ndarray:
        return asymmetric_two_state_occupancy(p0, forward, reverse, t)

    parameters, _ = curve_fit(
        model,
        times,
        occupancy,
        p0=[TRUE.initial_probability_state1, 2.2, 4.4],
        bounds=([0.0, 0.0, 0.0], [1.0, np.inf, np.inf]),
        maxfev=20000,
    )
    return parameters


def main() -> None:
    rows = []
    for sample_count in (10, 50, 200):
        times = np.linspace(0.0, 3.0, sample_count)
        occupancy = asymmetric_two_state_occupancy(
            TRUE.initial_probability_state1,
            TRUE.forward_rate_per_second,
            TRUE.reverse_rate_per_second,
            times,
        )
        compact_wire = encode_compact_kinetic_record(FRAME, HOST, MESSAGE_ID, TRUE, KEY)
        trace_wire = encode_trace_companion(FRAME, HOST, MESSAGE_ID, times, occupancy, KEY)
        compact = decode_compact_kinetic_record(compact_wire, HOST, KEY)
        trace = decode_trace_companion(trace_wire, HOST, KEY)
        reconstructed = reconstruct_compact_response(compact, trace.sample_clock_values)
        fitted = fit_trace(trace.sample_clock_values, trace.occupancy_state1)
        descriptor_errors = [
            abs(compact.parameters.initial_probability_state1 - TRUE.initial_probability_state1),
            abs(compact.parameters.forward_rate_per_second - TRUE.forward_rate_per_second),
            abs(compact.parameters.reverse_rate_per_second - TRUE.reverse_rate_per_second),
        ]
        trace_parameter_errors = [
            abs(float(fitted[0]) - TRUE.initial_probability_state1),
            abs(float(fitted[1]) - TRUE.forward_rate_per_second),
            abs(float(fitted[2]) - TRUE.reverse_rate_per_second),
        ]
        rows.append(
            {
                "sample_count": sample_count,
                "precision_significant_digits": 6,
                "compact_record_bytes": len(compact_wire),
                "sampled_trace_record_bytes": len(trace_wire),
                "trace_extra_bytes": len(trace_wire) - len(compact_wire),
                "compact_max_abs_response_error": float(
                    np.max(np.abs(reconstructed - trace.occupancy_state1))
                ),
                "compact_max_abs_parameter_error": max(descriptor_errors),
                "trace_fit_p0_error": trace_parameter_errors[0],
                "trace_fit_forward_rate_error_s-1": trace_parameter_errors[1],
                "trace_fit_reverse_rate_error_s-1": trace_parameter_errors[2],
                "frame_recovered_by_compact": compact.frame == FRAME,
                "frame_recovered_by_trace": trace.frame == FRAME,
                "host_identity_verified": True,
            }
        )

    repetitions = 500
    times = np.linspace(0.0, 3.0, 50)
    occupancy = asymmetric_two_state_occupancy(
        TRUE.initial_probability_state1,
        TRUE.forward_rate_per_second,
        TRUE.reverse_rate_per_second,
        times,
    )
    compact_wire = encode_compact_kinetic_record(FRAME, HOST, MESSAGE_ID, TRUE, KEY)
    trace_wire = encode_trace_companion(FRAME, HOST, MESSAGE_ID, times, occupancy, KEY)
    timing_values = {
        "compact_encode_ms": [],
        "compact_decode_ms": [],
        "trace_encode_ms": [],
        "trace_decode_ms": [],
    }
    for _ in range(repetitions):
        start = perf_counter_ns()
        encode_compact_kinetic_record(FRAME, HOST, MESSAGE_ID, TRUE, KEY)
        timing_values["compact_encode_ms"].append((perf_counter_ns() - start) / 1e6)
        start = perf_counter_ns()
        decode_compact_kinetic_record(compact_wire, HOST, KEY)
        timing_values["compact_decode_ms"].append((perf_counter_ns() - start) / 1e6)
        start = perf_counter_ns()
        encode_trace_companion(FRAME, HOST, MESSAGE_ID, times, occupancy, KEY)
        timing_values["trace_encode_ms"].append((perf_counter_ns() - start) / 1e6)
        start = perf_counter_ns()
        decode_trace_companion(trace_wire, HOST, KEY)
        timing_values["trace_decode_ms"].append((perf_counter_ns() - start) / 1e6)
    timing_row = {
        "sample_count": 50,
        "precision_significant_digits": 6,
        **{name: statistics.median(values) for name, values in timing_values.items()},
        "repetitions": repetitions,
    }
    output = Path(__file__).with_name("kinetic-storage-results.csv")
    with output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    timing_output = Path(__file__).with_name("kinetic-storage-timing.csv")
    with timing_output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(timing_row))
        writer.writeheader()
        writer.writerow(timing_row)
    print(output)
    print(timing_output)


if __name__ == "__main__":
    main()
