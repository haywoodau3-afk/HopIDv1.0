"""Authenticated records that bind a HopID payload to source and reference files."""

from __future__ import annotations

from dataclasses import dataclass
import hashlib
import hmac
import json
from typing import Any


_SCHEMA = "hopID-source-record-v1"


def _canonical(value: dict[str, Any]) -> bytes:
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("utf-8")


def _key(key: bytes) -> None:
    if not isinstance(key, bytes) or len(key) < 16:
        raise ValueError("source record key must contain at least 16 bytes")


def _metadata(value: dict[str, Any], name: str) -> dict[str, Any]:
    if not isinstance(value, dict) or any(not isinstance(key, str) or not key for key in value):
        raise ValueError(f"{name} must be a mapping with nonempty text keys")
    try:
        _canonical(value)
    except (TypeError, ValueError) as error:
        raise ValueError(f"{name} must contain finite JSON values") from error
    return value


@dataclass(frozen=True)
class DecodedSourceRecord:
    """Recovered payload and provenance fields after authentication and file checks."""

    source_id: str
    source_version: str
    source_sha256: str
    reference_id: str
    reference_sha256: str
    message_id: str
    frame: bytes
    descriptors: dict[str, Any]
    model_parameters: dict[str, Any]


def encode_source_record(
    frame: bytes,
    source_bytes: bytes,
    source_id: str,
    source_version: str,
    reference_bytes: bytes,
    reference_id: str,
    message_id: str,
    descriptors: dict[str, Any],
    model_parameters: dict[str, Any],
    key: bytes,
) -> bytes:
    """Encode payload, provenance, metrics, and file hashes under one HMAC."""

    _key(key)
    if not isinstance(frame, bytes) or not frame:
        raise ValueError("source record frame must be nonempty bytes")
    if not isinstance(source_bytes, bytes) or not source_bytes:
        raise ValueError("source record source file must be nonempty bytes")
    if not isinstance(reference_bytes, bytes) or not reference_bytes:
        raise ValueError("source record reference file must be nonempty bytes")
    for value, name in ((source_id, "source id"), (source_version, "source version"),
                        (reference_id, "reference id"), (message_id, "message id")):
        if not isinstance(value, str) or not value:
            raise ValueError(f"source record {name} must be nonempty text")
    payload = {
        "schema": _SCHEMA,
        "source_id": source_id,
        "source_version": source_version,
        "source_sha256": hashlib.sha256(source_bytes).hexdigest(),
        "reference_id": reference_id,
        "reference_sha256": hashlib.sha256(reference_bytes).hexdigest(),
        "message_id": message_id,
        "frame_hex": frame.hex(),
        "descriptors": _metadata(descriptors, "descriptors"),
        "model_parameters": _metadata(model_parameters, "model parameters"),
    }
    return _canonical({
        **payload,
        "hmac_sha256": hmac.new(key, _canonical(payload), hashlib.sha256).hexdigest(),
    }) + b"\n"


def decode_source_record(
    wire: bytes,
    source_bytes: bytes,
    reference_bytes: bytes,
    key: bytes,
) -> DecodedSourceRecord:
    """Authenticate a record and require both bound source files to match."""

    _key(key)
    if not isinstance(wire, bytes) or not wire:
        raise ValueError("source record is missing")
    if not isinstance(source_bytes, bytes) or not source_bytes:
        raise ValueError("source record source file must be nonempty bytes")
    if not isinstance(reference_bytes, bytes) or not reference_bytes:
        raise ValueError("source record reference file must be nonempty bytes")
    try:
        record = json.loads(wire)
    except (UnicodeDecodeError, json.JSONDecodeError) as error:
        raise ValueError("source record is not valid JSON") from error
    expected_fields = {
        "schema", "source_id", "source_version", "source_sha256", "reference_id",
        "reference_sha256", "message_id", "frame_hex", "descriptors", "model_parameters",
        "hmac_sha256",
    }
    if not isinstance(record, dict) or set(record) != expected_fields:
        raise ValueError("source record fields differ from schema")
    if record["schema"] != _SCHEMA:
        raise ValueError("unsupported source record schema")
    if record["source_sha256"] != hashlib.sha256(source_bytes).hexdigest():
        raise ValueError("source record source file mismatch")
    if record["reference_sha256"] != hashlib.sha256(reference_bytes).hexdigest():
        raise ValueError("source record reference file mismatch")
    unsigned = {name: value for name, value in record.items() if name != "hmac_sha256"}
    expected_tag = hmac.new(key, _canonical(unsigned), hashlib.sha256).hexdigest()
    if not isinstance(record["hmac_sha256"], str) or not hmac.compare_digest(
        record["hmac_sha256"], expected_tag
    ):
        raise ValueError("source record authentication failed")
    for field in ("source_id", "source_version", "reference_id", "message_id"):
        if not isinstance(record[field], str) or not record[field]:
            raise ValueError(f"source record {field} is missing")
    if not isinstance(record["frame_hex"], str) or not record["frame_hex"]:
        raise ValueError("source record frame is missing")
    try:
        frame = bytes.fromhex(record["frame_hex"])
    except ValueError as error:
        raise ValueError("source record frame is invalid") from error
    if not frame:
        raise ValueError("source record frame is missing")
    descriptors = _metadata(record["descriptors"], "descriptors")
    model_parameters = _metadata(record["model_parameters"], "model parameters")
    return DecodedSourceRecord(
        record["source_id"], record["source_version"], record["source_sha256"],
        record["reference_id"], record["reference_sha256"], record["message_id"], frame,
        descriptors, model_parameters,
    )
