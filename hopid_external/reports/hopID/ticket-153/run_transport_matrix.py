"""Fresh E8 companion attempts for five messages across five prior-exposed files."""

from __future__ import annotations

import csv
import hashlib
import json
import secrets
import sys
import time
from pathlib import Path

import run_e8 as e8
from markgray.hopID.structure import select_nearest_ca_pair
from markgray.hopID.watermark import IntegrityError


ROOT = Path(__file__).resolve().parents[3]
HOST_DIR = ROOT / "reports/hopID/ticket-68/evidence/t63-development-panel-v2/originals"
OUT = ROOT / "reports/hopID/ticket-162"
HOSTS = ("1HRC", "1UBQ", "1TSR", "4ZAU", "6PXV")
MESSAGES = (
    "Gray & Winkler",
    "Rudolph Marcus",
    "electron relay",
    "tunneling path",
    "redox coupling",
)


def _sha(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _csv(path: Path, rows: list[dict[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def _single_attempt(
    *, message_id: str, plaintext: bytes, host_id: str, host: bytes,
    coordinates: list[list[float]], selected: dict[str, object],
    sample_times: object, aes_key: bytes, hmac_key: bytes, nonce: bytes,
) -> tuple[dict[str, object], list[dict[str, object]]]:
    started = time.perf_counter()
    compressed = plaintext
    frame_len = len(e8.MAGIC) + 12 + len(compressed) + 16
    header = {
        "schema": "hopID-e8-sidecar-stream-v1",
        "protocol_version": e8.PROTOCOL_VERSION,
        "payload_class": message_id,
        "arm": "aes_gcm",
        "compression": "none",
        "fec": "none",
        "host_sha256": _sha(host),
        "logical_frame_bytes": frame_len,
        "logical_frame_bits": frame_len * 8,
        "encoded_sidecar_count": frame_len * 8,
        "source_payload_bytes": len(plaintext),
        "pre_encryption_bytes": len(compressed),
        "ciphertext_and_tag_bytes": len(compressed) + 16,
        "nonce_bytes": 12,
        "gcm_tag_bytes": 16,
    }
    aad = e8._canonical_json(header)
    encrypted = e8.aes_gcm_encrypt(compressed, key=aes_key, nonce=nonce, aad=aad)
    logical_frame = e8.MAGIC + nonce + encrypted
    if len(logical_frame) != 54:
        raise AssertionError("14-byte uncompressed AES-GCM frame must be 54 bytes")
    records = e8.encode_sidecar_stream(
        e8._bytes_to_bits(logical_frame), host, coordinates,
        hmac_key=hmac_key, sample_times=sample_times,
    )
    decoded = e8.decode_sidecar_stream(records, host, coordinates, hmac_key=hmac_key)
    recovered = e8._decode_logical_frame(decoded, header, aes_key, aad)
    clean = recovered == plaintext
    wire, sidecar_bytes, envelope_bytes = e8._wire_bytes(header, records)

    wrong_key = bytes([hmac_key[0] ^ 1]) + hmac_key[1:]
    try:
        e8.decode_sidecar_stream(records, host, coordinates, hmac_key=wrong_key)
        wrong_key_rejected = False
    except IntegrityError:
        wrong_key_rejected = True

    other_host = next(candidate for candidate in HOSTS if candidate != host_id)
    other_host_bytes = (HOST_DIR / f"{other_host}.pdb").read_bytes()
    other_coordinates, _ = select_nearest_ca_pair(other_host_bytes)
    try:
        e8.decode_sidecar_stream(records, other_host_bytes, other_coordinates, hmac_key=hmac_key)
        wrong_host_rejected = False
    except IntegrityError:
        wrong_host_rejected = True

    missing = list(records)
    missing[0] = None
    try:
        incomplete_bits = e8.decode_sidecar_stream(
            missing, host, coordinates, hmac_key=hmac_key, allow_erasures=True,
        )
        e8._decode_logical_frame(incomplete_bits, header, aes_key, aad)
        missing_rejected = False
    except (ValueError, ArithmeticError):
        missing_rejected = True

    elapsed = time.perf_counter() - started
    attempt = {
        "message_id": message_id,
        "message_utf8": plaintext.decode("ascii"),
        "payload_bytes": len(plaintext),
        "payload_sha256": _sha(plaintext),
        "host_id": host_id,
        "host_sha256": _sha(host),
        "host_bytes": len(host),
        "selected_residues": ";".join(
            f"{item['chain']}:CA:{item['residue_number']}" for item in selected["residues"]
        ),
        "virtual_anchor_distance_A": f"{selected['distance_angstrom']:.9f}",
        "logical_frame_bytes": len(logical_frame),
        "sidecar_count": len(records),
        "sidecar_bytes": sidecar_bytes,
        "envelope_bytes": envelope_bytes,
        "companion_wire_bytes": len(wire),
        "wire_sha256": _sha(wire),
        "clean_exact_recovery": clean,
        "wrong_key_rejected": wrong_key_rejected,
        "mismatched_host_rejected": wrong_host_rejected,
        "missing_record_rejected": missing_rejected,
        "elapsed_seconds": f"{elapsed:.6f}",
        "keys_saved": False,
    }
    controls = [
        {"message_id": message_id, "host_id": host_id, "control": "wrong HMAC key", "expected": "reject", "observed": "reject" if wrong_key_rejected else "accepted", "pass": wrong_key_rejected},
        {"message_id": message_id, "host_id": host_id, "control": "mismatched host", "expected": "reject", "observed": "reject" if wrong_host_rejected else "accepted", "pass": wrong_host_rejected},
        {"message_id": message_id, "host_id": host_id, "control": "first sidecar missing", "expected": "incomplete frame failure", "observed": "failed" if missing_rejected else "accepted", "pass": missing_rejected},
    ]
    return attempt, controls


def run() -> dict[str, object]:
    messages = [(f"M{index+1}", text.encode("ascii")) for index, text in enumerate(MESSAGES)]
    if any(len(payload) != 14 for _, payload in messages):
        raise ValueError("frozen transport messages must each be 14 ASCII bytes")
    aes_key = secrets.token_bytes(32)
    hmac_key = secrets.token_bytes(32)
    used_nonces: set[bytes] = set()
    attempts: list[dict[str, object]] = []
    controls: list[dict[str, object]] = []
    host_metadata = []
    started = time.perf_counter()
    for host_id in HOSTS:
        host = (HOST_DIR / f"{host_id}.pdb").read_bytes()
        coordinates, selected = select_nearest_ca_pair(host)
        if not 4.0 <= float(selected["distance_angstrom"]) <= 6.0:
            raise ValueError(f"{host_id}: selected pair lies outside frozen window")
        _, _, sample_times, relax_time = e8._model(coordinates)
        host_metadata.append({
            "host_id": host_id, "path": str((HOST_DIR / f"{host_id}.pdb").relative_to(ROOT)),
            "sha256": _sha(host), "bytes": len(host), "selected_residues": selected["residues"],
            "distance_A": selected["distance_angstrom"], "tau_s": relax_time,
            "prior_exposure": "T63/T68 development panel",
        })
        for message_id, plaintext in messages:
            nonce = secrets.token_bytes(12)
            if nonce in used_nonces:
                raise RuntimeError("duplicate AES-GCM nonce under ephemeral run key")
            used_nonces.add(nonce)
            attempt, control_rows = _single_attempt(
                message_id=message_id, plaintext=plaintext, host_id=host_id,
                host=host, coordinates=coordinates, selected=selected,
                sample_times=sample_times, aes_key=aes_key, hmac_key=hmac_key, nonce=nonce,
            )
            attempts.append(attempt)
            controls.extend(control_rows)
    if len(attempts) != 25 or len(used_nonces) != 25:
        raise AssertionError("expected 25 unique message-host attempts and nonces")
    _csv(OUT / "transport-attempts.csv", attempts)
    _csv(OUT / "transport-controls.csv", controls)
    resource_rows = []
    for host_id in HOSTS:
        host_attempts = [row for row in attempts if row["host_id"] == host_id]
        resource_rows.append({
            "host_id": host_id, "messages": len(host_attempts),
            "total_payload_bytes": sum(int(row["payload_bytes"]) for row in host_attempts),
            "total_sidecars": sum(int(row["sidecar_count"]) for row in host_attempts),
            "total_sidecar_bytes": sum(int(row["sidecar_bytes"]) for row in host_attempts),
            "total_envelope_bytes": sum(int(row["envelope_bytes"]) for row in host_attempts),
            "total_companion_wire_bytes": sum(int(row["companion_wire_bytes"]) for row in host_attempts),
            "source_host_bytes_charged_separately": next(x["bytes"] for x in host_metadata if x["host_id"] == host_id),
            "source_host_sha256": next(x["sha256"] for x in host_metadata if x["host_id"] == host_id),
        })
    _csv(OUT / "resource-ledger.csv", resource_rows)
    summary = {
        "protocol_version": "hopID-153-157-v1",
        "freeze_sha256": json.loads((ROOT / "reports/hopID/ticket-157/freeze.json").read_text())["manifest_sha256"],
        "messages": [{"id": message_id, "text": payload.decode("ascii"), "bytes": len(payload), "sha256": _sha(payload)} for message_id, payload in messages],
        "hosts": host_metadata,
        "assigned_clean_attempts": len(attempts),
        "clean_exact_recoveries": sum(bool(row["clean_exact_recovery"]) for row in attempts),
        "control_attempts": len(controls),
        "control_passes": sum(bool(row["pass"]) for row in controls),
        "unique_nonce_count": len(used_nonces),
        "keys_saved": False,
        "population_or_holdout_claim": False,
        "elapsed_seconds": time.perf_counter() - started,
        "host_group_count": 0,
        "host_exposure": "all five host files were previously used in T63/T68 development",
        "carrier": "external ordered HMAC-authenticated one-bit sidecars paired with unchanged PDB bytes",
        "physical_electron_transfer_measured": False,
    }
    (OUT / "transport-summary.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")
    (OUT / "comparison.md").write_text(
        "# T162 · Fresh message transport and response-reader controls\n\n"
        "The new digital arm paired five fixed 14-byte messages with each of five prior-exposed T68 development PDB files. The deposited coordinate bytes were read and not modified. Each message used the public E8 AES-GCM frame and ordered one-bit HMAC sidecars. This is a finite software transport demonstration, not protein-population validation or physical electron transfer.\n\n"
        f"Observed outcome: {summary['clean_exact_recoveries']}/{summary['assigned_clean_attempts']} clean exact recoveries and {summary['control_passes']}/{summary['control_attempts']} expected negative-control outcomes. Every encrypted logical frame is 54 bytes and has {attempts[0]['sidecar_count']} one-bit sidecars. Per-pair serialized bytes vary with ciphertext and response records; exact rows are in `transport-attempts.csv`. Keys are not retained.\n\n"
        "The five structures and three historical T68 comparison arms are prior context, not a new independent comparison. The response-reader analysis is in `../ticket-159` through `../ticket-161`; it has separate units and endpoints. No static-carrier head-to-head is claimed because this run did not measure a matched static transport arm.\n",
        encoding="utf-8")
    return summary


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, sort_keys=True))
