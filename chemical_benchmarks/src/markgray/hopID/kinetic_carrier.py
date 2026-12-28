"""Authenticated compact kinetic-parameter and full-trace carrier records."""

from __future__ import annotations

from dataclasses import dataclass
import hashlib
import hmac
import json
import math
from typing import Any

import numpy as np

from markgray.hopID.kinetics import asymmetric_two_state_occupancy


_PARAMETER_SCHEMA = "hopID-kinetic-parameters-v1"
_TRACE_SCHEMA = "hopID-kinetic-trace-v1"
_SIGNIFICANT_DIGITS = 6


def _canonical(value: dict[str, Any]) -> bytes:
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("utf-8")


def _validate_key(key: bytes) -> None:
    if not isinstance(key, bytes) or len(key) < 16:
        raise ValueError("kinetic carrier key must contain at least 16 bytes")


def _quantize(value: float) -> str:
    return format(float(value), f".{_SIGNIFICANT_DIGITS}g")


def _encode(payload: dict[str, Any], key: bytes) -> bytes:
    signed = {
        **payload,
        "hmac_sha256": hmac.new(key, _canonical(payload), hashlib.sha256).hexdigest(),
    }
    return _canonical(signed) + b"\n"


def _decode(wire: bytes, host_bytes: bytes, key: bytes, schema: str) -> dict[str, Any]:
    _validate_key(key)
    if not isinstance(wire, bytes) or not wire:
        raise ValueError("kinetic carrier record is missing")
    if not isinstance(host_bytes, bytes) or not host_bytes:
        raise ValueError("kinetic carrier host must be nonempty bytes")
    try:
        record = json.loads(wire)
    except (UnicodeDecodeError, json.JSONDecodeError) as error:
        raise ValueError("kinetic carrier record is not valid JSON") from error
    if not isinstance(record, dict) or record.get("schema") != schema:
        raise ValueError("unsupported kinetic carrier schema")
    if record.get("host_sha256") != hashlib.sha256(host_bytes).hexdigest():
        raise ValueError("kinetic carrier host mismatch")
    if not isinstance(record.get("hmac_sha256"), str):
        raise ValueError("kinetic carrier authentication tag is missing")
    unsigned = {name: value for name, value in record.items() if name != "hmac_sha256"}
    expected = hmac.new(key, _canonical(unsigned), hashlib.sha256).hexdigest()
    if not hmac.compare_digest(record["hmac_sha256"], expected):
        raise ValueError("kinetic carrier authentication failed")
    if record.get("precision_significant_digits") != _SIGNIFICANT_DIGITS:
        raise ValueError("unsupported kinetic carrier precision")
    if not isinstance(record.get("message_id"), str) or not record["message_id"]:
        raise ValueError("kinetic carrier message id is missing")
    if not isinstance(record.get("frame_hex"), str) or not record["frame_hex"]:
        raise ValueError("kinetic carrier frame is missing")
    try:
        frame = bytes.fromhex(record["frame_hex"])
    except ValueError as error:
        raise ValueError("kinetic carrier frame hex is invalid") from error
    if not frame:
        raise ValueError("kinetic carrier frame is missing")
    return {**record, "frame": frame}


@dataclass(frozen=True)
class KineticParameters:
    """Two-state initial occupancy and directional rates in s^-1."""

    initial_probability_state1: float
    forward_rate_per_second: float
    reverse_rate_per_second: float

    def __post_init__(self) -> None:
        values = (
            self.initial_probability_state1,
            self.forward_rate_per_second,
            self.reverse_rate_per_second,
        )
        if any(not math.isfinite(value) for value in values):
            raise ValueError("kinetic parameters must be finite")
        if not 0.0 <= self.initial_probability_state1 <= 1.0:
            raise ValueError("initial probability must be in [0, 1]")
        if self.forward_rate_per_second < 0.0 or self.reverse_rate_per_second < 0.0:
            raise ValueError("kinetic rates must be nonnegative")
        if self.forward_rate_per_second + self.reverse_rate_per_second <= 0.0:
            raise ValueError("kinetic rates cannot both be zero")


@dataclass(frozen=True)
class DecodedKineticRecord:
    frame: bytes
    message_id: str
    parameters: KineticParameters


@dataclass(frozen=True)
class DecodedTraceRecord:
    frame: bytes
    message_id: str
    sample_clock_values: np.ndarray
    occupancy_state1: np.ndarray
    time_basis: str


def encode_compact_kinetic_record(
    frame: bytes,
    host_bytes: bytes,
    message_id: str,
    parameters: KineticParameters,
    key: bytes,
) -> bytes:
    """Encode the message and three two-state parameters at fixed precision."""

    _validate_key(key)
    if not isinstance(frame, bytes) or not frame:
        raise ValueError("kinetic carrier frame must be nonempty bytes")
    if not isinstance(host_bytes, bytes) or not host_bytes:
        raise ValueError("kinetic carrier host must be nonempty bytes")
    if not isinstance(message_id, str) or not message_id:
        raise ValueError("kinetic carrier message id must be nonempty text")
    if not isinstance(parameters, KineticParameters):
        raise TypeError("parameters must be KineticParameters")
    payload = {
        "schema": _PARAMETER_SCHEMA,
        "host_sha256": hashlib.sha256(host_bytes).hexdigest(),
        "message_id": message_id,
        "frame_hex": frame.hex(),
        "precision_significant_digits": _SIGNIFICANT_DIGITS,
        "initial_probability_state1": _quantize(parameters.initial_probability_state1),
        "forward_rate_per_second": _quantize(parameters.forward_rate_per_second),
        "reverse_rate_per_second": _quantize(parameters.reverse_rate_per_second),
    }
    return _encode(payload, key)


def decode_compact_kinetic_record(
    wire: bytes,
    host_bytes: bytes,
    key: bytes,
) -> DecodedKineticRecord:
    """Authenticate and recover a compact parameter record."""

    record = _decode(wire, host_bytes, key, _PARAMETER_SCHEMA)
    expected_fields = {
        "schema",
        "host_sha256",
        "message_id",
        "frame_hex",
        "precision_significant_digits",
        "initial_probability_state1",
        "forward_rate_per_second",
        "reverse_rate_per_second",
        "hmac_sha256",
    }
    if set(record) != expected_fields | {"frame"}:
        raise ValueError("kinetic parameter record fields differ from schema")
    try:
        parameters = KineticParameters(
            initial_probability_state1=float(record["initial_probability_state1"]),
            forward_rate_per_second=float(record["forward_rate_per_second"]),
            reverse_rate_per_second=float(record["reverse_rate_per_second"]),
        )
    except (TypeError, ValueError) as error:
        raise ValueError("kinetic parameter values are invalid") from error
    return DecodedKineticRecord(record["frame"], record["message_id"], parameters)


def reconstruct_compact_response(
    record: DecodedKineticRecord,
    sample_times_seconds: list[float] | tuple[float, ...] | np.ndarray,
) -> np.ndarray:
    """Reconstruct the expected state-1 trace at caller-supplied physical times."""

    if not isinstance(record, DecodedKineticRecord):
        raise TypeError("record must be DecodedKineticRecord")
    parameters = record.parameters
    return asymmetric_two_state_occupancy(
        parameters.initial_probability_state1,
        parameters.forward_rate_per_second,
        parameters.reverse_rate_per_second,
        sample_times_seconds,
    )


def _validated_trace(
    sample_times_seconds: list[float] | tuple[float, ...] | np.ndarray,
    occupancy_state1: list[float] | tuple[float, ...] | np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    times = np.asarray(sample_times_seconds, dtype=float)
    occupancy = np.asarray(occupancy_state1, dtype=float)
    if times.ndim != 1 or times.size == 0 or not np.all(np.isfinite(times)):
        raise ValueError("trace times must be a nonempty finite vector")
    if np.any(times < 0.0) or np.any(np.diff(times) <= 0.0):
        raise ValueError("trace times must be nonnegative and strictly increasing")
    if occupancy.shape != times.shape or not np.all(np.isfinite(occupancy)):
        raise ValueError("trace occupancy must be finite and match the time grid")
    if np.any(occupancy < 0.0) or np.any(occupancy > 1.0):
        raise ValueError("trace occupancy must be in [0, 1]")
    return times, occupancy


def encode_trace_companion(
    frame: bytes,
    host_bytes: bytes,
    message_id: str,
    sample_times_seconds: list[float] | tuple[float, ...] | np.ndarray,
    occupancy_state1: list[float] | tuple[float, ...] | np.ndarray,
    key: bytes,
    *,
    time_basis: str = "physical_seconds",
) -> bytes:
    """Encode an authenticated sampled trace using the same message and host binding."""

    _validate_key(key)
    if not isinstance(frame, bytes) or not frame:
        raise ValueError("kinetic carrier frame must be nonempty bytes")
    if not isinstance(host_bytes, bytes) or not host_bytes:
        raise ValueError("kinetic carrier host must be nonempty bytes")
    if not isinstance(message_id, str) or not message_id:
        raise ValueError("kinetic carrier message id must be nonempty text")
    if time_basis not in {"physical_seconds", "normalized_total_rate"}:
        raise ValueError("unsupported kinetic trace time basis")
    times, occupancy = _validated_trace(sample_times_seconds, occupancy_state1)
    payload = {
        "schema": _TRACE_SCHEMA,
        "host_sha256": hashlib.sha256(host_bytes).hexdigest(),
        "message_id": message_id,
        "frame_hex": frame.hex(),
        "precision_significant_digits": _SIGNIFICANT_DIGITS,
        "sample_clock_values": [_quantize(value) for value in times],
        "occupancy_state1": [_quantize(value) for value in occupancy],
        "time_basis": time_basis,
    }
    return _encode(payload, key)


def decode_trace_companion(wire: bytes, host_bytes: bytes, key: bytes) -> DecodedTraceRecord:
    """Authenticate and recover a sampled kinetic trace."""

    record = _decode(wire, host_bytes, key, _TRACE_SCHEMA)
    expected_fields = {
        "schema",
        "host_sha256",
        "message_id",
        "frame_hex",
        "precision_significant_digits",
        "sample_clock_values",
        "occupancy_state1",
        "time_basis",
        "hmac_sha256",
    }
    if set(record) != expected_fields | {"frame"}:
        raise ValueError("kinetic trace record fields differ from schema")
    if not isinstance(record["sample_clock_values"], list) or not isinstance(
        record["occupancy_state1"], list
    ):
        raise ValueError("kinetic trace arrays are missing")
    if record["time_basis"] not in {"physical_seconds", "normalized_total_rate"}:
        raise ValueError("unsupported kinetic trace time basis")
    try:
        times, occupancy = _validated_trace(
            [float(value) for value in record["sample_clock_values"]],
            [float(value) for value in record["occupancy_state1"]],
        )
    except (TypeError, ValueError) as error:
        raise ValueError("kinetic trace values are invalid") from error
    return DecodedTraceRecord(record["frame"], record["message_id"], times, occupancy, record["time_basis"])
