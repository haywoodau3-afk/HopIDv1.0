"""Authenticated static ET descriptor records for HopID carrier comparisons."""

from __future__ import annotations

from dataclasses import dataclass
import hashlib
import hmac
import json
import math
from typing import Any


_SCHEMA = "hopID-static-et-v1"
_SIGNIFICANT_DIGITS = 6
_DESCRIPTOR_FIELDS = {
    "distance_angstrom",
    "forward_rate_per_second",
    "reverse_rate_per_second",
}


def _canonical(value: dict[str, Any]) -> bytes:
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("utf-8")


def _validate_key(key: bytes) -> None:
    if not isinstance(key, bytes) or len(key) < 16:
        raise ValueError("ET static companion key must contain at least 16 bytes")


@dataclass(frozen=True)
class ETDescriptor:
    """Compact numerical descriptor values with fixed six-significant-digit precision."""

    distance_angstrom: float
    forward_rate_per_second: float
    reverse_rate_per_second: float | None

    def __post_init__(self) -> None:
        values = [self.distance_angstrom, self.forward_rate_per_second]
        if self.reverse_rate_per_second is not None:
            values.append(self.reverse_rate_per_second)
        if any(not math.isfinite(value) for value in values):
            raise ValueError("ET descriptor values must be finite")
        if self.distance_angstrom <= 0.0:
            raise ValueError("ET descriptor distance must be positive")
        if self.forward_rate_per_second < 0.0 or (
            self.reverse_rate_per_second is not None and self.reverse_rate_per_second < 0.0
        ):
            raise ValueError("ET descriptor rates must be nonnegative")
        if self.forward_rate_per_second == 0.0 and (
            self.reverse_rate_per_second is None or self.reverse_rate_per_second == 0.0
        ):
            raise ValueError("ET descriptor rates cannot both be zero")


@dataclass(frozen=True)
class DecodedETStaticRecord:
    """Authenticated message frame and ET descriptor values recovered from a record."""

    frame: bytes
    message_id: str
    descriptor: ETDescriptor


def _descriptor_payload(descriptor: ETDescriptor) -> dict[str, str]:
    if not isinstance(descriptor, ETDescriptor):
        raise TypeError("descriptor must be ETDescriptor")
    return {
        "distance_angstrom": format(descriptor.distance_angstrom, f".{_SIGNIFICANT_DIGITS}g"),
        "forward_rate_per_second": format(
            descriptor.forward_rate_per_second, f".{_SIGNIFICANT_DIGITS}g"
        ),
        "reverse_rate_per_second": (
            None
            if descriptor.reverse_rate_per_second is None
            else format(descriptor.reverse_rate_per_second, f".{_SIGNIFICANT_DIGITS}g")
        ),
    }


def encode_static_et_companion(
    frame: bytes,
    host_bytes: bytes,
    message_id: str,
    descriptor: ETDescriptor,
    key: bytes,
) -> bytes:
    """Encode message and static ET values in one host-bound authenticated record."""

    _validate_key(key)
    if not isinstance(frame, bytes) or not frame:
        raise ValueError("ET static companion frame must be nonempty bytes")
    if not isinstance(host_bytes, bytes) or not host_bytes:
        raise ValueError("ET static companion host must be nonempty bytes")
    if not isinstance(message_id, str) or not message_id:
        raise ValueError("ET static companion message id must be nonempty text")
    payload = {
        "schema": _SCHEMA,
        "host_sha256": hashlib.sha256(host_bytes).hexdigest(),
        "message_id": message_id,
        "frame_hex": frame.hex(),
        "descriptor": _descriptor_payload(descriptor),
        "precision_significant_digits": _SIGNIFICANT_DIGITS,
    }
    record = {
        **payload,
        "hmac_sha256": hmac.new(key, _canonical(payload), hashlib.sha256).hexdigest(),
    }
    return _canonical(record) + b"\n"


def decode_static_et_companion(
    wire: bytes,
    host_bytes: bytes,
    key: bytes,
) -> DecodedETStaticRecord:
    """Authenticate, host-bind, and decode a static ET descriptor record."""

    _validate_key(key)
    if not isinstance(wire, bytes) or not wire:
        raise ValueError("ET static companion record is missing")
    if not isinstance(host_bytes, bytes) or not host_bytes:
        raise ValueError("ET static companion host must be nonempty bytes")
    try:
        record = json.loads(wire)
    except (UnicodeDecodeError, json.JSONDecodeError) as error:
        raise ValueError("ET static companion is not valid JSON") from error
    expected_fields = {
        "schema",
        "host_sha256",
        "message_id",
        "frame_hex",
        "descriptor",
        "precision_significant_digits",
        "hmac_sha256",
    }
    if not isinstance(record, dict) or set(record) != expected_fields:
        raise ValueError("ET static companion fields differ from schema")
    if record["schema"] != _SCHEMA:
        raise ValueError("unsupported ET static companion schema")
    if record["host_sha256"] != hashlib.sha256(host_bytes).hexdigest():
        raise ValueError("ET static companion host mismatch")
    unsigned = {name: value for name, value in record.items() if name != "hmac_sha256"}
    expected = hmac.new(key, _canonical(unsigned), hashlib.sha256).hexdigest()
    if not isinstance(record["hmac_sha256"], str) or not hmac.compare_digest(
        record["hmac_sha256"], expected
    ):
        raise ValueError("ET static companion authentication failed")
    if record["precision_significant_digits"] != _SIGNIFICANT_DIGITS:
        raise ValueError("unsupported ET descriptor precision")
    if not isinstance(record["message_id"], str) or not record["message_id"]:
        raise ValueError("ET static companion message id is missing")
    if not isinstance(record["frame_hex"], str) or not record["frame_hex"]:
        raise ValueError("ET static companion frame is missing")
    try:
        frame = bytes.fromhex(record["frame_hex"])
    except ValueError as error:
        raise ValueError("ET static companion frame hex is invalid") from error
    if not frame:
        raise ValueError("ET static companion frame is missing")
    descriptor = record["descriptor"]
    if not isinstance(descriptor, dict) or set(descriptor) != _DESCRIPTOR_FIELDS:
        raise ValueError("ET descriptor fields differ from schema")
    try:
        decoded_descriptor = ETDescriptor(
            distance_angstrom=float(descriptor["distance_angstrom"]),
            forward_rate_per_second=float(descriptor["forward_rate_per_second"]),
            reverse_rate_per_second=(
                None
                if descriptor["reverse_rate_per_second"] is None
                else float(descriptor["reverse_rate_per_second"])
            ),
        )
    except (TypeError, ValueError) as error:
        raise ValueError("ET descriptor values are invalid") from error
    return DecodedETStaticRecord(frame, record["message_id"], decoded_descriptor)
