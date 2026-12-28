"""Compare authenticated message-only and message-plus-ET static records."""

from __future__ import annotations

import csv
from pathlib import Path
import statistics
import sys
from time import perf_counter_ns

from markgray.hopID.et_static_carrier import (
    ETDescriptor,
    decode_static_et_companion,
    encode_static_et_companion,
)


ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "reports/hopID/ticket-153"))
from static_carrier import decode_static_companion, encode_static_companion  # noqa: E402


def main() -> None:
    host = (ROOT / "reports/hopID/ticket-169/structures/1jzf.cif").read_bytes()
    frame = b"paper-I-demo-frame: message=redox-pair; claim=coordinate-associated"
    message_id = "1jzf-1jzg-reference-pair"
    key = b"paper-i-demonstration-key-32bytes"
    descriptor = ETDescriptor(
        distance_angstrom=16.596678,
        forward_rate_per_second=3.0e6,
        reverse_rate_per_second=None,
    )

    message_wire = encode_static_companion(frame, host, message_id, key)
    et_wire = encode_static_et_companion(frame, host, message_id, descriptor, key)
    decoded_message = decode_static_companion(message_wire, host, key)
    decoded_et = decode_static_et_companion(et_wire, host, key)
    if (
        decoded_message != frame
        or decoded_et.frame != frame
        or abs(decoded_et.descriptor.distance_angstrom - descriptor.distance_angstrom) > 5e-5
        or decoded_et.descriptor.forward_rate_per_second != descriptor.forward_rate_per_second
        or decoded_et.descriptor.reverse_rate_per_second is not None
    ):
        raise AssertionError("independent record decoding did not recover the declared values")
    invalid_rejected = False
    try:
        decode_static_et_companion(et_wire, host + b"changed", key)
    except ValueError:
        invalid_rejected = True
    if not invalid_rejected:
        raise AssertionError("coordinate-substituted record was accepted")

    repetitions = 500
    timings: dict[str, list[float]] = {"message_only_encode_ms": [], "message_only_decode_ms": [], "et_record_encode_ms": [], "et_record_decode_ms": []}
    for _ in range(repetitions):
        start = perf_counter_ns()
        encode_static_companion(frame, host, message_id, key)
        timings["message_only_encode_ms"].append((perf_counter_ns() - start) / 1e6)
        start = perf_counter_ns()
        decode_static_companion(message_wire, host, key)
        timings["message_only_decode_ms"].append((perf_counter_ns() - start) / 1e6)
        start = perf_counter_ns()
        encode_static_et_companion(frame, host, message_id, descriptor, key)
        timings["et_record_encode_ms"].append((perf_counter_ns() - start) / 1e6)
        start = perf_counter_ns()
        decode_static_et_companion(et_wire, host, key)
        timings["et_record_decode_ms"].append((perf_counter_ns() - start) / 1e6)

    row = {
        "case": message_id,
        "host_sha256": __import__("hashlib").sha256(host).hexdigest(),
        "frame_bytes": len(frame),
        "message_only_record_bytes": len(message_wire),
        "et_descriptor_record_bytes": len(et_wire),
        "extra_descriptor_bytes": len(et_wire) - len(message_wire),
        "message_decode_ok": True,
        "et_message_decode_ok": True,
        "et_descriptor_decode_ok": True,
        "wrong_coordinate_rejected": invalid_rejected,
        "repetitions": repetitions,
        **{name: statistics.median(values) for name, values in timings.items()},
    }
    output = Path(__file__).with_name("static-carrier-results.csv")
    with output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(row))
        writer.writeheader()
        writer.writerow(row)
    print(output)


if __name__ == "__main__":
    main()
