"""Additive matched E8 versus static companion comparison for T162."""

from __future__ import annotations

import csv
import hashlib
import json
import secrets
import time
from pathlib import Path

import run_e8 as e8
from markgray.hopID.structure import select_nearest_ca_pair
from markgray.hopID.watermark import IntegrityError
from static_carrier import decode_static_companion, encode_static_companion


ROOT = Path(__file__).resolve().parents[3]
HOST_DIR = ROOT / "reports/hopID/ticket-68/evidence/t63-development-panel-v2/originals"
OUT = ROOT / "reports/hopID/ticket-162"
HOSTS = ("1HRC", "1UBQ", "1TSR", "4ZAU", "6PXV")
MESSAGES = ("Gray & Winkler", "Rudolph Marcus", "electron relay", "tunneling path", "redox coupling")


def _sha(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _write_csv(path: Path, rows: list[dict[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def _expect_rejection(action) -> bool:
    try:
        action()
    except (ValueError, IntegrityError):
        return True
    return False


def run() -> dict[str, object]:
    aes_key = secrets.token_bytes(32)
    hmac_key = secrets.token_bytes(32)
    used_nonces: set[bytes] = set()
    rows: list[dict[str, object]] = []
    controls: list[dict[str, object]] = []
    per_host: list[dict[str, object]] = []
    started = time.perf_counter()
    for host_id in HOSTS:
        host = (HOST_DIR / f"{host_id}.pdb").read_bytes()
        coordinates, selected = select_nearest_ca_pair(host)
        _, _, sample_times, relaxation_time = e8._model(coordinates)
        for message_index, message in enumerate(MESSAGES, start=1):
            plaintext = message.encode("ascii")
            if len(plaintext) != 14:
                raise ValueError("paired message bytes differ from frozen v1 list")
            nonce = secrets.token_bytes(12)
            if nonce in used_nonces:
                raise RuntimeError("duplicate AES-GCM nonce in T162 v2")
            used_nonces.add(nonce)
            logical_frame_bytes = len(e8.MAGIC) + len(nonce) + len(plaintext) + 16
            header = {
                "schema": "hopID-e8-sidecar-stream-v1",
                "protocol_version": e8.PROTOCOL_VERSION,
                "payload_class": f"M{message_index}",
                "arm": "aes_gcm",
                "compression": "none",
                "fec": "none",
                "host_sha256": _sha(host),
                "logical_frame_bytes": logical_frame_bytes,
                "logical_frame_bits": logical_frame_bytes * 8,
                "encoded_sidecar_count": logical_frame_bytes * 8,
                "source_payload_bytes": len(plaintext),
                "pre_encryption_bytes": len(plaintext),
                "ciphertext_and_tag_bytes": len(plaintext) + 16,
                "nonce_bytes": len(nonce),
                "gcm_tag_bytes": 16,
            }
            aad = e8._canonical_json(header)
            ciphertext_and_tag = e8.aes_gcm_encrypt(plaintext, key=aes_key, nonce=nonce, aad=aad)
            frame = e8.MAGIC + nonce + ciphertext_and_tag
            if len(frame) != 54:
                raise AssertionError("frozen 14-byte AES-GCM frame length changed")

            started_pair = time.perf_counter()
            bits = e8._bytes_to_bits(frame)
            records = e8.encode_sidecar_stream(bits, host, coordinates, hmac_key=hmac_key, sample_times=sample_times)
            e8_wire, sidecar_bytes, envelope_bytes = e8._wire_bytes(header, records)
            e8_decoded = e8.decode_sidecar_stream(records, host, coordinates, hmac_key=hmac_key)
            e8_plaintext = e8._decode_logical_frame(e8_decoded, header, aes_key, aad)

            static_wire = encode_static_companion(frame, host, f"M{message_index}", hmac_key)
            static_frame = decode_static_companion(static_wire, host, hmac_key)
            static_nonce = static_frame[len(e8.MAGIC):len(e8.MAGIC)+12]
            static_ciphertext = static_frame[len(e8.MAGIC)+12:]
            static_plaintext = e8.aes_gcm_decrypt(static_ciphertext, key=aes_key, nonce=static_nonce, aad=aad)
            e8_clean = e8_plaintext == plaintext
            static_clean = static_frame == frame and static_plaintext == plaintext

            other_host_id = next(candidate for candidate in HOSTS if candidate != host_id)
            other_host = (HOST_DIR / f"{other_host_id}.pdb").read_bytes()
            other_coords, _ = select_nearest_ca_pair(other_host)
            wrong_key = bytes([hmac_key[0] ^ 1]) + hmac_key[1:]
            e8_wrong_key = _expect_rejection(lambda: e8.decode_sidecar_stream(records, host, coordinates, hmac_key=wrong_key))
            static_wrong_key = _expect_rejection(lambda: decode_static_companion(static_wire, host, wrong_key))
            e8_wrong_host = _expect_rejection(lambda: e8.decode_sidecar_stream(records, other_host, other_coords, hmac_key=hmac_key))
            static_wrong_host = _expect_rejection(lambda: decode_static_companion(static_wire, other_host, hmac_key))
            missing_records = list(records)
            missing_records[0] = None
            def e8_missing_rejected() -> None:
                erased = e8.decode_sidecar_stream(missing_records, host, coordinates, hmac_key=hmac_key, allow_erasures=True)
                e8._decode_logical_frame(erased, header, aes_key, aad)
            e8_missing = _expect_rejection(e8_missing_rejected)
            static_missing = _expect_rejection(lambda: decode_static_companion(b"", host, hmac_key))

            pair_id = f"M{message_index}-{host_id}"
            elapsed = time.perf_counter() - started_pair
            rows.append({
                "pair_id": pair_id, "message_id": f"M{message_index}", "message_utf8": message,
                "payload_bytes": len(plaintext), "payload_sha256": _sha(plaintext),
                "host_id": host_id, "host_sha256": _sha(host), "host_bytes": len(host),
                "selected_residues": ";".join(f"{item['chain']}:CA:{item['residue_number']}" for item in selected["residues"]),
                "virtual_anchor_distance_A": f"{selected['distance_angstrom']:.9f}",
                "relaxation_time_s": f"{relaxation_time:.12g}", "logical_frame_bytes": len(frame),
                "same_frame_both_carriers": static_frame == frame, "frame_sha256": _sha(frame),
                "e8_sidecars": len(records), "e8_sidecar_bytes": sidecar_bytes,
                "e8_envelope_bytes": envelope_bytes, "e8_wire_bytes": len(e8_wire),
                "e8_wire_sha256": _sha(e8_wire), "e8_clean_recovery": e8_clean,
                "static_wire_bytes": len(static_wire), "static_wire_sha256": _sha(static_wire),
                "static_clean_recovery": static_clean,
                "e8_wrong_key_rejected": e8_wrong_key, "static_wrong_key_rejected": static_wrong_key,
                "e8_wrong_host_rejected": e8_wrong_host, "static_wrong_host_rejected": static_wrong_host,
                "e8_missing_record_rejected": e8_missing, "static_missing_frame_rejected": static_missing,
                "elapsed_seconds": f"{elapsed:.6f}", "keys_saved": False,
            })
            controls.extend([
                {"pair_id": pair_id, "carrier": carrier, "control": control, "expected": "reject", "observed": "reject" if passed else "accepted", "pass": passed}
                for carrier, control, passed in (
                    ("E8", "wrong HMAC key", e8_wrong_key), ("static", "wrong HMAC key", static_wrong_key),
                    ("E8", "mismatched host", e8_wrong_host), ("static", "mismatched host", static_wrong_host),
                    ("E8", "first record missing", e8_missing), ("static", "frame missing", static_missing),
                )
            ])
        host_rows = [row for row in rows if row["host_id"] == host_id]
        per_host.append({
            "host_id": host_id, "host_sha256": _sha(host), "host_bytes_charged_separately": len(host),
            "paired_message_count": len(host_rows), "total_payload_bytes": sum(int(row["payload_bytes"]) for row in host_rows),
            "e8_sidecars": sum(int(row["e8_sidecars"]) for row in host_rows),
            "e8_sidecar_bytes": sum(int(row["e8_sidecar_bytes"]) for row in host_rows),
            "e8_envelope_bytes": sum(int(row["e8_envelope_bytes"]) for row in host_rows),
            "e8_wire_bytes": sum(int(row["e8_wire_bytes"]) for row in host_rows),
            "static_wire_bytes": sum(int(row["static_wire_bytes"]) for row in host_rows),
        })

    _write_csv(OUT / "transport-paired-v2.csv", rows)
    _write_csv(OUT / "transport-controls-v2.csv", controls)
    _write_csv(OUT / "resource-ledger-v2.csv", per_host)
    summary = {
        "protocol_version": "hopID-T162-transport-v2",
        "freeze_sha256": json.loads((OUT / "transport-freeze-v2.json").read_text())["manifest_sha256"],
        "paired_message_host_frames": len(rows),
        "same_logical_frame_count": sum(bool(row["same_frame_both_carriers"]) for row in rows),
        "e8_clean_recoveries": sum(bool(row["e8_clean_recovery"]) for row in rows),
        "static_clean_recoveries": sum(bool(row["static_clean_recovery"]) for row in rows),
        "negative_controls": len(controls), "negative_controls_passed": sum(bool(row["pass"]) for row in controls),
        "unique_nonce_count": len(used_nonces), "keys_saved": False,
        "previously_exposed_hosts": list(HOSTS), "independent_protein_groups": 0,
        "elapsed_seconds": time.perf_counter() - started,
        "physical_electron_transfer_measured": False,
        "static_arm_note": "local compact HMAC-authenticated opaque frame carrier; not the T68 static-response method",
    }
    (OUT / "transport-summary-v2.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")
    return summary


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, sort_keys=True))
