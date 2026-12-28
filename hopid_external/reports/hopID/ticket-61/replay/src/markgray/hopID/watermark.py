"""JSON sidecar records and recipient replay for one-bit HopID responses."""

from __future__ import annotations

from dataclasses import dataclass
import hashlib
import hmac
import json
import math
from typing import Any, Sequence

import numpy as np

from markgray.hopID.hopping import (
    MarcusParameters,
    path_generator,
    propagate_population,
)


MODEL_VERSION = "hopID-hypothetical-marcus-v1"
_ARTIFACT_FIELDS = {
    "schema_version",
    "model_version",
    "host_sha256",
    "site_coordinates_angstrom",
    "step_driving_forces_ev",
    "parameters",
    "sample_times_seconds",
    "response",
    "key_id",
    "authentication_tag",
}


class IntegrityError(ValueError):
    """Raised when a sidecar does not match its host, key or model inputs."""


@dataclass(frozen=True)
class ResponseArtifact:
    """Structure-associated response payload, without an expected answer."""

    schema_version: int
    model_version: str
    host_sha256: str
    site_coordinates_angstrom: tuple[tuple[float, float, float], ...]
    step_driving_forces_ev: tuple[float, ...]
    parameters: MarcusParameters
    sample_times_seconds: tuple[float, ...]
    response: tuple[float, ...]
    key_id: str
    authentication_tag: str

    def to_dict(self) -> dict[str, Any]:
        return {
            "schema_version": self.schema_version,
            "model_version": self.model_version,
            "host_sha256": self.host_sha256,
            "site_coordinates_angstrom": [list(point) for point in self.site_coordinates_angstrom],
            "step_driving_forces_ev": list(self.step_driving_forces_ev),
            "parameters": {
                "reorganization_energy_ev": self.parameters.reorganization_energy_ev,
                "coupling_reference_ev": self.parameters.coupling_reference_ev,
                "reference_distance_angstrom": self.parameters.reference_distance_angstrom,
                "beta_per_angstrom": self.parameters.beta_per_angstrom,
                "temperature_kelvin": self.parameters.temperature_kelvin,
            },
            "sample_times_seconds": list(self.sample_times_seconds),
            "response": list(self.response),
            "key_id": self.key_id,
            "authentication_tag": self.authentication_tag,
        }

    def to_json(self) -> str:
        return json.dumps(self.to_dict(), sort_keys=True, separators=(",", ":"))

    @classmethod
    def from_dict(cls, record: dict[str, Any]) -> "ResponseArtifact":
        if set(record) != _ARTIFACT_FIELDS:
            missing = sorted(_ARTIFACT_FIELDS - set(record))
            extra = sorted(set(record) - _ARTIFACT_FIELDS)
            raise ValueError(f"artifact fields differ from schema, missing={missing}, extra={extra}")
        if record["schema_version"] != 1 or record["model_version"] != MODEL_VERSION:
            raise ValueError("unsupported artifact or model version")
        parameters = MarcusParameters(**record["parameters"])
        coordinates = tuple(
            tuple(float(value) for value in point)
            for point in record["site_coordinates_angstrom"]
        )
        if any(len(point) != 3 for point in coordinates):
            raise ValueError("each site coordinate must have three values")
        forces = tuple(float(value) for value in record["step_driving_forces_ev"])
        times = tuple(float(value) for value in record["sample_times_seconds"])
        response = tuple(float(value) for value in record["response"])
        if any(not math.isfinite(value) for value in (*forces, *times, *response)):
            raise ValueError("artifact numbers must be finite")
        if len(coordinates) < 2 or len(forces) != len(coordinates) - 1:
            raise ValueError("artifact path coordinates and driving forces disagree")
        if not times or len(times) != len(response):
            raise ValueError("artifact times and response must be nonempty and aligned")
        if any(value < 0.0 or value > 1.0 for value in response):
            raise ValueError("response probabilities must lie in [0, 1]")
        for value in (*coordinates,):
            if any(not math.isfinite(component) for component in value):
                raise ValueError("artifact coordinates must be finite")
        if not isinstance(record["host_sha256"], str) or len(record["host_sha256"]) != 64:
            raise ValueError("host_sha256 must be a SHA-256 hex digest")
        if not isinstance(record["key_id"], str) or not isinstance(
            record["authentication_tag"], str
        ):
            raise ValueError("key identifier and authentication tag must be strings")
        return cls(
            schema_version=1,
            model_version=MODEL_VERSION,
            host_sha256=record["host_sha256"],
            site_coordinates_angstrom=coordinates,
            step_driving_forces_ev=forces,
            parameters=parameters,
            sample_times_seconds=times,
            response=response,
            key_id=record["key_id"],
            authentication_tag=record["authentication_tag"],
        )

    @classmethod
    def from_json(cls, text: str) -> "ResponseArtifact":
        try:
            record = json.loads(text)
        except json.JSONDecodeError as error:
            raise ValueError("artifact is not valid JSON") from error
        if not isinstance(record, dict):
            raise ValueError("artifact JSON must contain an object")
        return cls.from_dict(record)


@dataclass(frozen=True)
class VerificationResult:
    recovered_bit: int
    candidate_rmse: tuple[float, float]
    structure_sha256: str
    authenticated_key_id: str


def _canonical_payload(record: dict[str, Any]) -> bytes:
    unsigned = {key: value for key, value in record.items() if key != "authentication_tag"}
    return json.dumps(unsigned, sort_keys=True, separators=(",", ":")).encode("utf-8")


def _validate_key(key: bytes) -> None:
    if not isinstance(key, bytes) or len(key) < 16:
        raise ValueError("key must contain at least 16 bytes")


def encode_bit(
    *,
    host_bytes: bytes,
    site_coordinates_angstrom: Sequence[Sequence[float]],
    step_driving_forces_ev: Sequence[float],
    parameters: MarcusParameters,
    key: bytes,
    bit: int,
    sample_times_seconds: Sequence[float],
) -> ResponseArtifact:
    """Create a sidecar whose sampled terminal-site occupancy encodes one bit."""

    _validate_key(key)
    if not isinstance(host_bytes, bytes) or not host_bytes:
        raise ValueError("host_bytes must be nonempty structure bytes")
    if bit not in (0, 1):
        raise ValueError("payload must be one bit")
    coordinates = np.asarray(site_coordinates_angstrom, dtype=float)
    generator = path_generator(coordinates, step_driving_forces_ev, parameters)
    initial = np.zeros(coordinates.shape[0], dtype=float)
    initial[-1 if bit == 1 else 0] = 1.0
    times = np.asarray(sample_times_seconds, dtype=float)
    populations = propagate_population(generator, initial, times)
    partial = ResponseArtifact(
        schema_version=1,
        model_version=MODEL_VERSION,
        host_sha256=hashlib.sha256(host_bytes).hexdigest(),
        site_coordinates_angstrom=tuple(tuple(float(x) for x in p) for p in coordinates),
        step_driving_forces_ev=tuple(float(x) for x in step_driving_forces_ev),
        parameters=parameters,
        sample_times_seconds=tuple(float(x) for x in times),
        response=tuple(float(x) for x in populations[-1]),
        key_id=hashlib.sha256(key).hexdigest()[:16],
        authentication_tag="",
    )
    record = partial.to_dict()
    record["authentication_tag"] = hmac.new(
        key, _canonical_payload(record), hashlib.sha256
    ).hexdigest()
    return ResponseArtifact.from_dict(record)


def verify_bit(
    artifact: ResponseArtifact,
    host_bytes: bytes,
    key: bytes,
    *,
    expected_site_coordinates_angstrom: Sequence[Sequence[float]],
) -> VerificationResult:
    """Authenticate the sidecar and decode the nearer model-predicted bit trace.

    Coordinates must be supplied by a recipient-side adapter from the host
    structure. A hash check alone cannot establish that virtual sites came
    from that structure.
    """

    _validate_key(key)
    if not isinstance(artifact, ResponseArtifact):
        raise TypeError("artifact must be a ResponseArtifact")
    if hashlib.sha256(host_bytes).hexdigest() != artifact.host_sha256:
        raise IntegrityError("structure digest does not match the sidecar")
    expected_coordinates = np.asarray(expected_site_coordinates_angstrom, dtype=float)
    record_coordinates = np.asarray(artifact.site_coordinates_angstrom, dtype=float)
    if expected_coordinates.shape != record_coordinates.shape or not np.allclose(
        expected_coordinates, record_coordinates, rtol=0.0, atol=1e-9
    ):
        raise IntegrityError("site coordinates do not match the recipient structure adapter")
    record = artifact.to_dict()
    tag = record["authentication_tag"]
    expected_tag = hmac.new(key, _canonical_payload(record), hashlib.sha256).hexdigest()
    expected_key_id = hashlib.sha256(key).hexdigest()[:16]
    if not hmac.compare_digest(tag, expected_tag) or artifact.key_id != expected_key_id:
        raise IntegrityError("key authentication failed")

    generator = path_generator(
        artifact.site_coordinates_angstrom,
        artifact.step_driving_forces_ev,
        artifact.parameters,
    )
    observed = np.asarray(artifact.response, dtype=float)
    errors = []
    for bit in (0, 1):
        initial = np.zeros(generator.shape[0], dtype=float)
        initial[-1 if bit else 0] = 1.0
        candidate = propagate_population(
            generator, initial, artifact.sample_times_seconds
        )[-1]
        errors.append(float(np.sqrt(np.mean((candidate - observed) ** 2))))
    if math.isclose(errors[0], errors[1], rel_tol=1e-12, abs_tol=1e-15):
        raise IntegrityError("the two bit responses are indistinguishable at these sample times")
    bit = 0 if errors[0] < errors[1] else 1
    return VerificationResult(
        recovered_bit=bit,
        candidate_rmse=(errors[0], errors[1]),
        structure_sha256=artifact.host_sha256,
        authenticated_key_id=artifact.key_id,
    )
