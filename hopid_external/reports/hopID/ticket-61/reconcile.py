"""Validate and summarize the frozen E8 result record using public run outputs."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent
EVIDENCE = ROOT / "evidence"


def _require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def reconcile_e8(results: dict[str, Any], protocol: dict[str, Any], host_bytes: bytes) -> dict[str, Any]:
    """Check frozen inputs, all 18 outcomes, controls, and disjoint wire costs."""
    protocol_version = protocol["protocol_version"]
    _require(results["protocol_version"] == protocol_version, "result/protocol version mismatch")
    host_sha256 = hashlib.sha256(host_bytes).hexdigest()
    expected_sha256 = protocol["structure"]["sha256"]
    _require(host_sha256 == expected_sha256, "host checksum differs from frozen protocol")
    _require(len(host_bytes) == protocol["structure"]["bytes"], "host byte length differs from frozen protocol")
    _require(results["structure"]["host_sha256"] == host_sha256, "result host checksum mismatch")

    cases = results["case_results"]
    expected_case_keys = {
        f"{payload}/{arm}/compress={str(compress).lower()}"
        for payload in ("meaningful", "compressible", "random")
        for arm in ("plaintext", "aes_gcm", "aes_gcm_hamming74")
        for compress in (False, True)
    }
    _require(set(cases) == expected_case_keys, "expected exactly 18 payload/arm/compression cases")

    clean_count = 0
    tamper_attempts = 0
    tamper_rejections = 0
    uncorrected_erasure_attempts = 0
    uncorrected_erasure_failures = 0
    hamming_cases = 0
    hamming_exact = 0
    hamming_erased_sidecars = 0

    for case_id, row in cases.items():
        ledger = row["ledger"]
        _require(row["transmitted_bytes"] == row["sidecar_bytes"] + row["outer_frame_bytes"],
                 f"wire-byte ledger mismatch in {case_id}")
        _require(ledger["sidecar_bytes"] == row["sidecar_bytes"], f"sidecar ledger mismatch in {case_id}")
        _require(ledger["frame_bytes"] == row["outer_frame_bytes"], f"frame ledger mismatch in {case_id}")
        _require(ledger["transmitted_bytes"] == row["transmitted_bytes"], f"total ledger mismatch in {case_id}")
        _require(ledger["transmitted_bits"] == row["transmitted_bytes"] * 8,
                 f"bit total mismatch in {case_id}")
        _require(ledger["encoded_payload_bits"] == row["sidecar_count"],
                 f"sidecar-bit count mismatch in {case_id}")
        expected_crypto_bytes = (
            ledger["hmac_binary_bytes"] + ledger["nonce_bytes"] + ledger["tag_bytes"]
        )
        _require(ledger["cryptographic_overhead_bytes"] == expected_crypto_bytes,
                 f"cryptographic overhead mismatch in {case_id}")

        clean = row["clean_round_trip"]
        _require(clean["exact_plaintext_recovery"] is True, f"clean recovery failed in {case_id}")
        _require(clean["failed_decryption_count"] == 0, f"clean decryption failed in {case_id}")
        clean_count += 1

        tamper = row["tamper_control"]
        encrypted = row["encrypted"] is True
        expected_attempts = 1 if encrypted else 0
        _require(tamper["attempts"] == expected_attempts, f"tamper attempt count mismatch in {case_id}")
        if encrypted:
            _require(tamper["authentication_rejection_observed"] is True,
                     f"tampered ciphertext was not rejected in {case_id}")
            _require(tamper["failed_decryption_count"] == 1, f"tamper rejection count mismatch in {case_id}")
        else:
            _require(tamper["failed_decryption_count"] == 0, f"unexpected tamper attempt in {case_id}")
        tamper_attempts += tamper["attempts"]
        tamper_rejections += tamper["failed_decryption_count"]

        erasure = row["erasure_control"]
        if row["arm"] == "aes_gcm_hamming74":
            hamming_cases += 1
            _require(erasure["one_erasure_per_hamming_block"] is True,
                     f"Hamming erasure pattern mismatch in {case_id}")
            _require(erasure["exact_plaintext_recovery"] is True,
                     f"Hamming erasure recovery failed in {case_id}")
            hamming_exact += int(erasure["exact_plaintext_recovery"])
            hamming_erased_sidecars += erasure["erased_sidecars"]
        else:
            uncorrected_erasure_attempts += 1
            _require(erasure["first_record_erased"] is True,
                     f"uncorrected erasure was not applied in {case_id}")
            _require(erasure["reconstruction_or_decryption_failed"] is True,
                     f"uncorrected erasure unexpectedly recovered in {case_id}")
            uncorrected_erasure_failures += int(erasure["reconstruction_or_decryption_failed"])

    allocation = results["allocation"]
    _require(clean_count == allocation["clean_round_trip_attempts"] == allocation["clean_exact_recoveries"] == 18,
             "clean round-trip summary does not reconcile")
    _require(tamper_attempts == allocation["tamper_control_attempts"] == 12,
             "tamper attempt summary does not reconcile")
    _require(tamper_rejections == allocation["tamper_control_rejections"] == 12,
             "tamper rejection summary does not reconcile")
    _require(uncorrected_erasure_attempts == uncorrected_erasure_failures == 12,
             "uncorrected erasure summary does not reconcile")
    _require(hamming_cases == hamming_exact == 6,
             "Hamming erasure summary does not reconcile")

    case_id = "meaningful/aes_gcm/compress=false"
    row = cases[case_id]
    magic_bytes = len(b"HOPID-E8-v1\n")
    ciphertext_and_tag_bytes = len(bytes.fromhex(row["ciphertext_and_tag_hex"]))
    frame_bytes = magic_bytes + row["ledger"]["nonce_bytes"] + ciphertext_and_tag_bytes
    _require(row["source_payload_bytes"] == 13, "meaningful payload length differs from E8 record")
    _require(row["ledger"]["net_payload_bits"] == 104, "meaningful net bit count differs from E8 record")
    _require(frame_bytes == row["logical_frame_bytes"] == 53, "AES-GCM binary frame length mismatch")
    _require(row["sidecar_count"] == row["ledger"]["encoded_payload_bits"] == 424,
             "meaningful gross sidecar bit count mismatch")
    _require(row["sidecar_bytes"] == 1_384_838 and row["outer_frame_bytes"] == 880,
             "meaningful wire component costs differ from frozen E8 result")
    _require(row["transmitted_bytes"] == 1_385_718, "meaningful companion wire total differs from E8 result")

    host_bytes_len = len(host_bytes)
    summary = {
        "protocol_version": protocol_version,
        "source_host_sha256": host_sha256,
        "source_host_bytes": host_bytes_len,
        "case_count": len(cases),
        "clean_exact_recoveries": clean_count,
        "tamper_controls": {"attempts": tamper_attempts, "rejections": tamper_rejections},
        "uncorrected_erasure_controls": {
            "attempts": uncorrected_erasure_attempts,
            "failures": uncorrected_erasure_failures,
        },
        "hamming_erasure_controls": {
            "cases": hamming_cases,
            "exact_recoveries": hamming_exact,
            "erased_sidecars": hamming_erased_sidecars,
        },
        "meaningful_aes_gcm_no_compression": {
            "payload_bytes": row["source_payload_bytes"],
            "gross_bits": row["sidecar_count"],
            "sidecar_count": row["sidecar_count"],
            "sidecar_bytes": row["sidecar_bytes"],
            "envelope_bytes": row["outer_frame_bytes"],
            "companion_wire_bytes": row["transmitted_bytes"],
            "host_pdb_bytes": host_bytes_len,
            "paired_package_bytes_if_host_is_sent": host_bytes_len + row["transmitted_bytes"],
        },
        "companion_removal": {
            "required_sidecars": row["sidecar_count"],
            "available_sidecars_after_removal": 0,
            "recoverable_bits_after_removal": 0,
            "exact_message_recovery": False,
        },
    }
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=EVIDENCE / "e8-results.json")
    parser.add_argument("--protocol", type=Path, default=EVIDENCE / "frozen-protocol.json")
    parser.add_argument("--host", type=Path, default=EVIDENCE / "1hrc.pdb")
    args = parser.parse_args()
    results = json.loads(args.results.read_text(encoding="utf-8"))
    protocol = json.loads(args.protocol.read_text(encoding="utf-8"))
    audit = reconcile_e8(results, protocol, args.host.read_bytes())
    print(json.dumps(audit, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
