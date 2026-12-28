"""Compact authenticated static companion used only for the T162 control."""

from __future__ import annotations

import hashlib
import hmac
import json
from typing import Any


_SCHEMA = "hopID-static-companion-v1"


def _canonical(value: dict[str, Any]) -> bytes:
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("utf-8")


def _validate_key(key: bytes) -> None:
    if not isinstance(key, bytes) or len(key) < 16:
        raise ValueError("static companion key must contain at least 16 bytes")


def encode_static_companion(frame: bytes, host_bytes: bytes, message_id: str, key: bytes) -> bytes:
    """Serialize the same opaque logical frame as a single static carrier."""
    _validate_key(key)
    if not isinstance(frame, bytes) or not frame:
        raise ValueError("static companion frame must be nonempty bytes")
    if not isinstance(host_bytes, bytes) or not host_bytes:
        raise ValueError("static companion host must be nonempty bytes")
    if not isinstance(message_id, str) or not message_id:
        raise ValueError("static companion message id must be nonempty text")
    payload = {
        "schema": _SCHEMA,
        "host_sha256": hashlib.sha256(host_bytes).hexdigest(),
        "message_id": message_id,
        "frame_hex": frame.hex(),
    }
    record = {**payload, "hmac_sha256": hmac.new(key, _canonical(payload), hashlib.sha256).hexdigest()}
    return _canonical(record) + b"\n"


def decode_static_companion(wire: bytes, host_bytes: bytes, key: bytes) -> bytes:
    """Authenticate and return the opaque frame for a matching host."""
    _validate_key(key)
    if not isinstance(wire, bytes) or not wire:
        raise ValueError("static companion wire record is missing")
    if not isinstance(host_bytes, bytes) or not host_bytes:
        raise ValueError("static companion host must be nonempty bytes")
    try:
        record = json.loads(wire)
    except (UnicodeDecodeError, json.JSONDecodeError) as error:
        raise ValueError("static companion is not valid JSON") from error
    if not isinstance(record, dict) or set(record) != {"schema", "host_sha256", "message_id", "frame_hex", "hmac_sha256"}:
        raise ValueError("static companion fields differ from schema")
    if record["schema"] != _SCHEMA:
        raise ValueError("unsupported static companion schema")
    if record["host_sha256"] != hashlib.sha256(host_bytes).hexdigest():
        raise ValueError("static companion host mismatch")
    if not isinstance(record["frame_hex"], str) or not record["frame_hex"]:
        raise ValueError("static companion frame is missing")
    if not isinstance(record["message_id"], str) or not record["message_id"]:
        raise ValueError("static companion message id is missing")
    tag = record["hmac_sha256"]
    unsigned = {name: value for name, value in record.items() if name != "hmac_sha256"}
    expected = hmac.new(key, _canonical(unsigned), hashlib.sha256).hexdigest()
    if not isinstance(tag, str) or not hmac.compare_digest(tag, expected):
        raise ValueError("static companion authentication failed")
    try:
        frame = bytes.fromhex(record["frame_hex"])
    except ValueError as error:
        raise ValueError("static companion frame hex is invalid") from error
    if not frame:
        raise ValueError("static companion frame is missing")
    return frame
