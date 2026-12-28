#!/usr/bin/env python3
"""Run a finite E8 message pipeline on RCSB PDB 1HRC with public v1 sidecars."""

from __future__ import annotations

import hashlib
import json
import platform
import random
import resource
import secrets
import time
import tracemalloc
import zlib
from dataclasses import dataclass
from pathlib import Path
from types import MappingProxyType
from typing import Any, Sequence

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from mpl_toolkits.mplot3d.art3d import Line3DCollection

from markgray.hopID.hopping import MarcusParameters, path_generator
from markgray.hopID.structure import parse_pdb_ca_atoms, select_nearest_ca_pair
from markgray.hopID.ticket37 import (
    aes_gcm_decrypt,
    aes_gcm_encrypt,
    hamming74_decode,
    hamming74_encode,
    size_ledger,
)
from markgray.hopID.watermark import IntegrityError, ResponseArtifact, encode_bit, verify_bit


ROOT = Path(__file__).resolve().parents[3]
PROTOCOL = ROOT / "experiments/hopID/ticket-37/frozen-protocol.json"
HOST = ROOT / "experiments/hopID/ticket-37/inputs/1hrc.pdb"
OUTPUT = ROOT / "reports/hopID/ticket-37"
FIGURES = OUTPUT / "figures"
MAGIC = b"HOPID-E8-v1\n"
PROTOCOL_VERSION = "hopID-37-E8-1.1"
PROTOCOL_FREEZE_COMMIT = "dded13d9595858dddd971d772b38a3ca96383cac"
SEED = 37037
MODEL_CONFIG = ROOT / "experiments/hopID/ticket-36/short-id-config.json"


@dataclass(frozen=True)
class ArmCapabilities:
    encrypted: bool
    fec_kind: str
    description: str


ARM_CAPABILITIES = MappingProxyType({
    "plaintext": ArmCapabilities(
        encrypted=False,
        fec_kind="none",
        description="optional zlib then unciphered frame bits; each v1 record remains HMAC-authenticated",
    ),
    "aes_gcm": ArmCapabilities(
        encrypted=True,
        fec_kind="none",
        description="optional zlib then AES-256-GCM; nonce and ciphertext/tag use ordered one-bit sidecars",
    ),
    "aes_gcm_hamming74": ArmCapabilities(
        encrypted=True,
        fec_kind="hamming-7-4",
        description="optional zlib, AES-256-GCM, then Hamming(7,4) over the binary payload frame",
    ),
})


def _arm_capabilities(arm: str) -> ArmCapabilities:
    try:
        return ARM_CAPABILITIES[arm]
    except KeyError as error:
        raise ValueError(f"unknown E8 arm {arm}") from error


def _canonical_json(value: Any) -> bytes:
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("utf-8")


def _sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def select_virtual_sites(pdb_bytes: bytes) -> tuple[list[list[float]], dict[str, Any]]:
    """Compatibility wrapper around the shared public C-alpha selector."""
    return select_nearest_ca_pair(pdb_bytes)


def _ca_atoms(pdb_bytes: bytes) -> list[dict[str, Any]]:
    """Compatibility wrapper around the shared public C-alpha parser."""
    return parse_pdb_ca_atoms(pdb_bytes)


def _heme_iron(pdb_bytes: bytes) -> list[float] | None:
    for line in pdb_bytes.decode("ascii").splitlines():
        if (line.startswith("HETATM") and line[17:20].strip() in {"HEC", "HEM"}
                and line[12:16].strip() == "FE"):
            return [float(line[30:38]), float(line[38:46]), float(line[46:54])]
    return None


def _model(coordinates: Sequence[Sequence[float]]):
    config = json.loads(MODEL_CONFIG.read_text(encoding="utf-8"))
    params = MarcusParameters(**config["marcus_parameters"])
    forces = [float(config["virtual_site_path"]["step_driving_force_ev"])]
    generator = path_generator(coordinates, forces, params)
    nonzero = [
        abs(float(value.real))
        for value in np.linalg.eigvals(generator)
        if abs(float(value.real)) > 1e-10
    ]
    if not nonzero:
        raise ValueError("selected virtual path has no nonzero relaxation rate")
    relaxation_time = 1.0 / min(nonzero)
    grid = config["sample_time_grid"]
    sample_times = np.linspace(
        float(grid["start"]), float(grid["stop"]),
        int(config["sample_count_per_bit_sidecar"])
    ) * relaxation_time
    return params, forces, sample_times, relaxation_time


def encode_sidecar_stream(
    bits: str,
    host_bytes: bytes,
    coordinates: Sequence[Sequence[float]],
    *,
    hmac_key: bytes,
    sample_times: Sequence[float] | None = None,
) -> list[dict[str, Any]]:
    """Encode a bit stream as ordered v1 one-bit response sidecars."""
    if not bits or any(bit not in "01" for bit in bits):
        raise ValueError("bits must be a nonempty binary string")
    if sample_times is None:
        params, forces, sample_times, _ = _model(coordinates)
    else:
        config = json.loads(MODEL_CONFIG.read_text(encoding="utf-8"))
        params = MarcusParameters(**config["marcus_parameters"])
        forces = [float(config["virtual_site_path"]["step_driving_force_ev"])]
    templates = {
        bit: encode_bit(
            host_bytes=host_bytes,
            site_coordinates_angstrom=coordinates,
            step_driving_forces_ev=forces,
            parameters=params,
            key=hmac_key,
            bit=int(bit),
            sample_times_seconds=sample_times,
        ).to_dict()
        for bit in sorted(set(bits))
    }
    return [dict(templates[bit]) for bit in bits]


def decode_sidecar_stream(
    artifacts: Sequence[dict[str, Any] | None],
    host_bytes: bytes,
    coordinates: Sequence[Sequence[float]],
    *,
    hmac_key: bytes,
    allow_erasures: bool = False,
) -> str:
    """Authenticate and decode ordered v1 sidecars; optional None entries are erasures."""
    config = json.loads(MODEL_CONFIG.read_text(encoding="utf-8"))
    params = MarcusParameters(**config["marcus_parameters"])
    forces = [float(config["virtual_site_path"]["step_driving_force_ev"])]
    decoded_cache: dict[bytes, int | None] = {}
    bits = []
    for record in artifacts:
        if record is None:
            if not allow_erasures:
                raise ValueError("sidecar stream contains a missing record")
            bits.append("?")
            continue
        key = _canonical_json(record)
        if key not in decoded_cache:
            try:
                result = verify_bit(
                    ResponseArtifact.from_dict(record), host_bytes, hmac_key,
                    expected_site_coordinates_angstrom=coordinates,
                )
            except IntegrityError as error:
                if not allow_erasures or str(error) != "key authentication failed":
                    raise
                decoded_cache[key] = None
            else:
                decoded_cache[key] = result.recovered_bit
        recovered_bit = decoded_cache[key]
        if recovered_bit is None:
            bits.append("?")
        else:
            bits.append(str(recovered_bit))
    return "".join(bits)


def _bytes_to_bits(value: bytes) -> str:
    return "".join(f"{byte:08b}" for byte in value)


def _bits_to_bytes(bits: str) -> bytes:
    if not bits or len(bits) % 8 or any(bit not in "01" for bit in bits):
        raise ValueError("decoded bit stream must contain complete bytes and no erasures")
    return bytes(int(bits[offset:offset + 8], 2) for offset in range(0, len(bits), 8))


def _wire_bytes(header: dict[str, Any], artifacts: Sequence[dict[str, Any] | None]):
    envelope = {"header": header, "records": list(artifacts)}
    wire = _canonical_json(envelope) + b"\n"
    sidecar_bytes = sum(
        len(_canonical_json(record)) for record in artifacts if record is not None
    )
    return wire, sidecar_bytes, len(wire) - sidecar_bytes


def _decode_logical_frame(
    decoded_bits: str, header: dict[str, Any], aes_key: bytes, aad: bytes
) -> bytes:
    capabilities = _arm_capabilities(header["arm"])
    if header["fec"] != capabilities.fec_kind:
        raise ValueError("logical frame FEC does not match its declared arm")
    frame_bits_len = int(header["logical_frame_bits"])
    if capabilities.fec_kind == "hamming-7-4":
        decoded_bits = hamming74_decode(decoded_bits, data_bit_length=frame_bits_len)
    if "?" in decoded_bits:
        raise ValueError("uncorrected sidecar erasure remains")
    frame = _bits_to_bytes(decoded_bits)
    if len(frame) != int(header["logical_frame_bytes"]) or not frame.startswith(MAGIC):
        raise ValueError("logical frame is incomplete or has the wrong marker")
    if capabilities.encrypted:
        nonce_start = len(MAGIC)
        nonce = frame[nonce_start:nonce_start + 12]
        ciphertext_and_tag = frame[nonce_start + 12:]
        return aes_gcm_decrypt(ciphertext_and_tag, key=aes_key, nonce=nonce, aad=aad)
    return frame[len(MAGIC):]


def _prepare_case(
    *,
    payload_class: str,
    arm: str,
    compress: bool,
    plaintext: bytes,
    host_bytes: bytes,
    coordinates: Sequence[Sequence[float]],
    sample_times: Sequence[float],
    aes_key: bytes,
    hmac_key: bytes,
    used_nonces: set[bytes],
) -> dict[str, Any]:
    compressed = zlib.compress(plaintext, level=9) if compress else plaintext
    capabilities = _arm_capabilities(arm)
    fec = capabilities.fec_kind == "hamming-7-4"
    encrypted = capabilities.encrypted
    nonce = secrets.token_bytes(12) if encrypted else b""
    if nonce:
        if nonce in used_nonces:
            raise RuntimeError("AES-GCM nonce reuse detected under the run key")
        used_nonces.add(nonce)

    tag_len = 16 if encrypted else 0
    payload_len = len(compressed) + tag_len
    frame_len = len(MAGIC) + (12 if encrypted else 0) + payload_len
    frame_bits_len = frame_len * 8
    encoded_bits_len = ((frame_bits_len + 3) // 4) * 7 if fec else frame_bits_len
    header = {
        "schema": "hopID-e8-sidecar-stream-v1",
        "protocol_version": PROTOCOL_VERSION,
        "payload_class": payload_class,
        "arm": arm,
        "compression": "zlib-9" if compress else "none",
        "fec": capabilities.fec_kind,
        "host_sha256": _sha256(host_bytes),
        "logical_frame_bytes": frame_len,
        "logical_frame_bits": frame_bits_len,
        "encoded_sidecar_count": encoded_bits_len,
        "source_payload_bytes": len(plaintext),
        "pre_encryption_bytes": len(compressed),
        "ciphertext_and_tag_bytes": payload_len,
        "nonce_bytes": len(nonce),
        "gcm_tag_bytes": tag_len,
    }
    aad = _canonical_json(header)
    if encrypted:
        ciphertext_and_tag = aes_gcm_encrypt(compressed, key=aes_key, nonce=nonce, aad=aad)
        logical_frame = MAGIC + nonce + ciphertext_and_tag
    else:
        ciphertext_and_tag = compressed
        logical_frame = MAGIC + compressed
    if len(logical_frame) != frame_len:
        raise ArithmeticError("logical frame length differs from frozen allocation")

    data_bits = _bytes_to_bits(logical_frame)
    if fec:
        transmitted_bits, hamming = hamming74_encode(data_bits)
    else:
        transmitted_bits = data_bits
        hamming = {
            "data_bits": len(data_bits), "padded_data_bits": len(data_bits),
            "padding_bits": 0, "encoded_bits": len(data_bits), "parity_bits": 0,
        }
    if len(transmitted_bits) != encoded_bits_len:
        raise ArithmeticError("encoded bit length differs from frozen allocation")

    records = encode_sidecar_stream(
        transmitted_bits, host_bytes, coordinates,
        hmac_key=hmac_key, sample_times=sample_times
    )
    decoded_bits = decode_sidecar_stream(
        records, host_bytes, coordinates, hmac_key=hmac_key
    )
    decoded_payload = _decode_logical_frame(decoded_bits, header, aes_key, aad)
    clean_plaintext = zlib.decompress(decoded_payload) if compress else decoded_payload
    clean_success = clean_plaintext == plaintext

    tamper_rejected = None
    if encrypted:
        tampered = bytearray(ciphertext_and_tag)
        tampered[-1] ^= 1
        try:
            aes_gcm_decrypt(bytes(tampered), key=aes_key, nonce=nonce, aad=aad)
            tamper_rejected = False
        except ValueError:
            tamper_rejected = True

    erasure_control = None
    if not fec:
        dropped = list(records)
        dropped[0] = None
        try:
            lossy_bits = decode_sidecar_stream(
                dropped, host_bytes, coordinates, hmac_key=hmac_key, allow_erasures=True
            )
            damaged_payload = _decode_logical_frame(lossy_bits, header, aes_key, aad)
            damaged_plaintext = zlib.decompress(damaged_payload) if compress else damaged_payload
            erasure_failed = damaged_plaintext != plaintext
        except (ValueError, ArithmeticError, zlib.error):
            erasure_failed = True
        erasure_control = {
            "first_record_erased": True,
            "reconstruction_or_decryption_failed": erasure_failed,
        }
    else:
        erased_records = list(records)
        erasure_positions = list(range(2, len(records), 7))
        for position in erasure_positions:
            erased_records[position] = None
        erased_bits = decode_sidecar_stream(
            erased_records, host_bytes, coordinates,
            hmac_key=hmac_key, allow_erasures=True
        )
        repaired_payload = _decode_logical_frame(erased_bits, header, aes_key, aad)
        repaired_plaintext = zlib.decompress(repaired_payload) if compress else repaired_payload
        erasure_control = {
            "erased_sidecars": len(erasure_positions),
            "one_erasure_per_hamming_block": True,
            "exact_plaintext_recovery": repaired_plaintext == plaintext,
        }

    wire, sidecar_size, frame_size = _wire_bytes(header, records)
    ledger = size_ledger(
        net_payload_bits=len(plaintext) * 8,
        encoded_payload_bits=len(transmitted_bits),
        nonce_bytes=len(nonce),
        tag_bytes=tag_len,
        parity_bits=hamming["parity_bits"],
        padding_bits=hamming["padding_bits"],
        hmac_bytes=len(records) * 32,
        sidecar_bytes=sidecar_size,
        frame_bytes=frame_size,
    )
    return {
        "payload_class": payload_class,
        "arm": arm,
        "compression": "zlib-9" if compress else "none",
        "source_payload_bytes": len(plaintext),
        "pre_encryption_bytes": len(compressed),
        "compression_delta_bytes": len(compressed) - len(plaintext),
        "encrypted": encrypted,
        "nonce_hex": nonce.hex() if nonce else None,
        "ciphertext_and_tag_hex": ciphertext_and_tag.hex() if encrypted else None,
        "ciphertext_preview_hex": ciphertext_and_tag[:16].hex() if encrypted else None,
        "sidecar_count": len(records),
        "sidecar_bytes": sidecar_size,
        "outer_frame_bytes": frame_size,
        "transmitted_bytes": ledger["transmitted_bytes"],
        "ledger": ledger,
        "clean_round_trip": {
            "exact_plaintext_recovery": clean_success,
            "failed_decryption_count": 0,
        },
        "erasure_control": erasure_control,
        "tamper_control": {
            "attempts": int(encrypted),
            "failed_decryption_count": int(encrypted and tamper_rejected),
            "authentication_rejection_observed": tamper_rejected,
        },
        "actual_wire_sha256": _sha256(wire),
        "sample_wire_prefix": wire[:160].decode("utf-8"),
        "logical_frame_bytes": frame_len,
        "logical_frame_sha256": _sha256(logical_frame),
    }


def run_experiment() -> dict[str, Any]:
    started = time.perf_counter()
    tracemalloc.start()
    protocol = json.loads(PROTOCOL.read_text(encoding="utf-8"))
    unknown_arms = set(protocol["arms"]) - ARM_CAPABILITIES.keys()
    if unknown_arms:
        raise ValueError(f"protocol names unknown E8 arms: {sorted(unknown_arms)}")
    host_bytes = HOST.read_bytes()
    if _sha256(host_bytes) != protocol["structure"]["sha256"]:
        raise ValueError("1HRC coordinate-file checksum differs from the frozen protocol")
    coordinates, selection = select_virtual_sites(host_bytes)
    params, forces, sample_times, relaxation_time = _model(coordinates)
    config = json.loads(MODEL_CONFIG.read_text(encoding="utf-8"))
    rng = random.Random(SEED)
    payloads = {
        "meaningful": protocol["payloads"]["meaningful"]["bytes_utf8"].encode("utf-8"),
        "compressible": b"ALANINE-GLYCINE-" * 8,
        "random": rng.randbytes(int(protocol["payloads"]["random"]["bytes"])),
    }
    aes_key = secrets.token_bytes(32)
    hmac_key = secrets.token_bytes(32)
    used_nonces: set[bytes] = set()
    records: dict[str, dict[str, Any]] = {}
    for payload_class, plaintext in payloads.items():
        for arm in protocol["arms"]:
            for compress in (False, True):
                case_id = f"{payload_class}/{arm}/compress={str(compress).lower()}"
                records[case_id] = _prepare_case(
                    payload_class=payload_class,
                    arm=arm,
                    compress=compress,
                    plaintext=plaintext,
                    host_bytes=host_bytes,
                    coordinates=coordinates,
                    sample_times=sample_times,
                    aes_key=aes_key,
                    hmac_key=hmac_key,
                    used_nonces=used_nonces,
                )

    current = records["meaningful/aes_gcm/compress=false"]
    elapsed = time.perf_counter() - started
    _, peak_traced_bytes = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    process_peak_rss = int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    host_digest = _sha256(host_bytes)
    return {
        "schema_version": 1,
        "ticket": "hopID-37",
        "protocol_version": PROTOCOL_VERSION,
        "activation_status": "activated",
        "structural_utility": {
            "source_pdb_bytes_modified": False,
            "primary_sequence_bytes_modified": False,
            "carrier": "external ordered response-sidecar stream",
            "protein_utility_metric_applicable": False,
            "protein_utility_metric_measured": False,
        },
        "threat_model": {
            **protocol["threat_model"],
            "observer_can_read_structure_and_sidecars": True,
            "recipient_has_separate_keys": True,
            "hmac_authentication_is_encryption": False,
            "keys_saved": False,
        },
        "structure": {
            "host_sha256": host_digest,
            "host_bytes": len(host_bytes),
            "pdb_entry": "1HRC",
            "title": "High-resolution three-dimensional structure of horse heart cytochrome c",
            "experimental_method": "X-ray diffraction",
            "resolution_angstrom": 1.90,
            "selected_sites": [
                f"{item['chain']}:CA:{item['residue_number']}" for item in selection["residues"]
            ],
            "site_coordinates_angstrom": coordinates,
            "site_distance_angstrom": selection["distance_angstrom"],
            "site_rule": selection["selection_rule"],
            "site_interpretation": (
                "actual deposited C-alpha positions used as hypothetical virtual anchors; "
                "not metal assignments"
            ),
            "heme_fe_coordinates_angstrom": _heme_iron(host_bytes),
            "heme_fe_role": "shown for structural context; excluded from the two-site hopping model",
        },
        "model": {
            "model_version": "hopID-hypothetical-marcus-v1",
            "parameters": config["marcus_parameters"],
            "step_driving_forces_ev": forces,
            "sample_count": len(sample_times),
            "relaxation_time_seconds": relaxation_time,
            "physical_electron_transfer_measured": False,
        },
        "payload_classes": {
            key: {
                "bytes": len(value),
                "sha256": _sha256(value),
                "source": (
                    "UTF-8 demonstration text" if key == "meaningful"
                    else "repeated synthetic ASCII sequence" if key == "compressible"
                    else f"random.Random(seed={SEED}).randbytes"
                ),
            }
            for key, value in payloads.items()
        },
        "arms": {
            arm: {
                "encrypted": ARM_CAPABILITIES[arm].encrypted,
                "fec_kind": ARM_CAPABILITIES[arm].fec_kind,
                "description": ARM_CAPABILITIES[arm].description,
            }
            for arm in protocol["arms"]
        },
        "case_results": records,
        "single_artifact": {
            "one_bit_sidecar_payload_bits": 1,
            "minimum_sidecars_per_source_byte_before_framing": 8,
            "multi_byte_payload_fits_single_artifact": False,
            "reason": "v1 carries one decoded bit per sidecar; multi-byte payloads require ordered streams",
        },
        "nonce_uniqueness": {
            "encryption_count": len(used_nonces),
            "unique_count": len(used_nonces),
            "all_unique_under_run_key": True,
            "keys_saved": False,
        },
        "claims": {
            "confidentiality_established": False,
            "encryption_security_established": False,
            "physical_electron_transfer_inferred": False,
        },
        "allocation": {
            "payload_seed": SEED,
            "payload_classes": len(payloads),
            "cases": len(records),
            "clean_round_trip_attempts": len(records),
            "clean_exact_recoveries": sum(
                int(row["clean_round_trip"]["exact_plaintext_recovery"])
                for row in records.values()
            ),
            "tamper_control_attempts": sum(
                row["tamper_control"]["attempts"] for row in records.values()
            ),
            "tamper_control_rejections": sum(
                row["tamper_control"]["failed_decryption_count"] for row in records.values()
            ),
            "confidence_intervals": None,
            "elapsed_seconds": elapsed,
            "peak_tracemalloc_bytes": peak_traced_bytes,
            "process_peak_rss_bytes": process_peak_rss,
        },
        "provenance": {
            "host_path": str(HOST.relative_to(ROOT)),
            "host_sha256": host_digest,
            "protocol_path": str(PROTOCOL.relative_to(ROOT)),
            "protocol_sha256": _sha256(PROTOCOL.read_bytes()),
            "protocol_freeze_commit": PROTOCOL_FREEZE_COMMIT,
            "runner_sha256": _sha256(Path(__file__).read_bytes()),
            "structure_adapter_sha256": _sha256((ROOT / "src/markgray/hopID/structure.py").read_bytes()),
            "codec_sha256": _sha256((ROOT / "src/markgray/hopID/ticket37.py").read_bytes()),
            "watermark_sha256": _sha256((ROOT / "src/markgray/hopID/watermark.py").read_bytes()),
        },
        "figure": {
            "png": "figures/e8-1hrc-encrypted-payload.png",
            "svg": "figures/e8-1hrc-encrypted-payload.svg",
            "ciphertext_preview_hex": current["ciphertext_preview_hex"],
            "nonce_hex": current["nonce_hex"],
        },
    }


def _render_figure(result: dict[str, Any]) -> None:
    FIGURES.mkdir(parents=True, exist_ok=True)
    host_bytes = HOST.read_bytes()
    atoms = parse_pdb_ca_atoms(host_bytes)
    xyz = np.asarray([atom["coordinate"] for atom in atoms])
    coords = np.asarray(result["structure"]["site_coordinates_angstrom"])
    fig = plt.figure(figsize=(14, 7.3), facecolor="white")
    left = fig.add_subplot(1, 2, 1, projection="3d")
    right = fig.add_subplot(1, 2, 2)
    left.set_title("Real structure coordinates · PDB 1HRC", loc="left",
                   fontsize=14, color="#17324d", fontweight="bold")
    segments = np.stack([xyz[:-1], xyz[1:]], axis=1)
    colors = plt.cm.viridis(np.linspace(0.1, 0.9, len(segments)))
    left.add_collection3d(Line3DCollection(segments, colors=colors, linewidths=3.2))
    left.scatter(xyz[:, 0], xyz[:, 1], xyz[:, 2], s=5, color="#4a708b", alpha=0.42)
    left.scatter(coords[:, 0], coords[:, 1], coords[:, 2], s=150,
                 color="#f4a261", edgecolor="#17324d", linewidth=1.1, depthshade=True,
                 label="Hypothetical HopID model anchors")
    for index, residue in enumerate(result["structure"]["selected_sites"]):
        left.text(coords[index, 0], coords[index, 1], coords[index, 2] + 2.5,
                  residue, color="#17324d", fontsize=9, ha="center")
    delta = coords[1] - coords[0]
    left.quiver(coords[0, 0], coords[0, 1], coords[0, 2],
                delta[0], delta[1], delta[2], color="#d55e00",
                arrow_length_ratio=0.16, linewidth=2.5)
    iron = result["structure"]["heme_fe_coordinates_angstrom"]
    if iron is not None:
        left.scatter([iron[0]], [iron[1]], [iron[2]], s=190, marker="*",
                     color="#d55e00", edgecolor="white", linewidth=0.8,
                     label="Deposited heme Fe (context)")
    left.set_xlim(float(xyz[:, 0].min()), float(xyz[:, 0].max()))
    left.set_ylim(float(xyz[:, 1].min()), float(xyz[:, 1].max()))
    left.set_zlim(float(xyz[:, 2].min()), float(xyz[:, 2].max()))
    left.view_init(elev=22, azim=48)
    left.set_axis_off()
    left.legend(loc="upper left", fontsize=8, frameon=False)
    left.text2D(
        0.02, 0.02,
        "Amber: Cα A62/A65 used as assumed virtual sites.\n"
        "Heme Fe is shown for context and is excluded from the two-site model.",
        transform=left.transAxes, fontsize=9, color="#687684",
    )

    right.set_xlim(0, 1)
    right.set_ylim(0, 1)
    right.axis("off")
    right.set_title("Encrypted message carried as one-bit sidecars", loc="left",
                    fontsize=14, color="#17324d", fontweight="bold")
    boxes = [
        (0.08, 0.73, 0.84, 0.13, "Plaintext · MEET AT 09:30", "#e8f0f6"),
        (0.08, 0.53, 0.84, 0.13, "AES-256-GCM · fresh nonce · 128-bit tag", "#fff1d6"),
        (0.08, 0.31, 0.84, 0.16,
         "Ciphertext + nonce + tag → ordered v1 sidecars\n"
         + result["figure"]["ciphertext_preview_hex"] + "…",
         "#e4f4f0"),
        (0.08, 0.08, 0.84, 0.15, "Recipient: authenticate → decode bits → AES-GCM decrypt", "#e8f0f6"),
    ]
    for x, y, width, height, text, color in boxes:
        rect = plt.Rectangle((x, y), width, height, facecolor=color,
                             edgecolor="#17324d", linewidth=1.0, transform=right.transAxes)
        right.add_patch(rect)
        right.text(x + width / 2, y + height / 2, text, ha="center", va="center",
                   fontsize=9, color="#17324d", transform=right.transAxes)
    for start, end in [((0.5, 0.72), (0.5, 0.67)), ((0.5, 0.52), (0.5, 0.48)),
                       ((0.5, 0.30), (0.5, 0.25))]:
        right.annotate("", xy=end, xytext=start, xycoords="axes fraction",
                       arrowprops={"arrowstyle": "->", "color": "#687684", "lw": 1.8})
    right.text(
        0.08, 0.01,
        "The PDB is real; selected anchors and Marcus hopping are assumptions.\n"
        "HMAC authenticates sidecars; AES-GCM encrypts payload bytes.",
        fontsize=8.5, color="#d55e00", transform=right.transAxes,
    )
    fig.tight_layout()
    png = FIGURES / "e8-1hrc-encrypted-payload.png"
    svg = FIGURES / "e8-1hrc-encrypted-payload.svg"
    fig.savefig(png, dpi=180, facecolor="white")
    fig.savefig(svg, facecolor="white", metadata={"Date": None})
    svg.write_text("\n".join(line.rstrip() for line in svg.read_text().splitlines()) + "\n")
    plt.close(fig)


def _render_markdown(result: dict[str, Any]) -> str:
    lines = [
        "# Ticket 37 · E8 encrypted sidecar payloads on a real structure",
        "",
        "**Status:** Activated by the user-requested confidential-message demonstration. "
        "This is a finite digital round-trip experiment, not a protein-population study.",
        "",
        "## Structural utility scope",
        "",
        "E8 leaves the deposited PDB bytes and any corresponding primary-sequence bytes unchanged. "
        "It carries data in a separate external response-sidecar stream. No protein structural "
        "utility metric applies to this digital sidecar demonstration, and none was measured.",
        "",
        "## Structure and model",
        "",
        f"The host is the experimentally determined horse-heart cytochrome-c entry 1HRC "
        f"({result['structure']['resolution_angstrom']:.2f} Å X-ray structure; "
        f"{result['structure']['host_bytes']} bytes; SHA-256 "
        f"{result['structure']['host_sha256']}). The adapter selected "
        f"{', '.join(result['structure']['selected_sites'])}, separated by "
        f"{result['structure']['site_distance_angstrom']:.4f} Å. These deposited Cα "
        "coordinates are treated as hypothetical virtual model sites. The deposited heme "
        "iron is shown as context, not included in this two-site path.",
        "",
        "The model uses the ticket-36 Marcus parameter set, zero assumed driving force, and "
        f"{result['model']['sample_count']} samples from 0.001 to 0.2 relaxation times. "
        "No electron transfer was measured or inferred.",
        "",
        "## Payload and recovery results",
        "",
        "| Payload | Arm | Compression | Source bytes | Sidecars | Sidecar bytes | Frame bytes | Total wire bytes | Clean recovery | Erasure recovery |",
        "|---|---|---|---:|---:|---:|---:|---:|---|---|",
    ]
    for row in result["case_results"].values():
        erasure = row["erasure_control"]
        erasure_text = (
            "n/a" if ARM_CAPABILITIES[row["arm"]].fec_kind != "hamming-7-4"
            else f"{erasure['exact_plaintext_recovery']} ({erasure['erased_sidecars']} erased)"
        )
        lines.append(
            f"| {row['payload_class']} | {row['arm']} | {row['compression']} | "
            f"{row['source_payload_bytes']} | {row['sidecar_count']} | {row['sidecar_bytes']} | "
            f"{row['outer_frame_bytes']} | {row['transmitted_bytes']} | "
            f"{row['clean_round_trip']['exact_plaintext_recovery']} | {erasure_text} |"
        )
    lines.extend([
        "",
        "The AES-GCM arms use one fresh ephemeral 256-bit key for the run and a unique "
        "96-bit nonce per encryption. The key is never stored. Each encrypted body includes the 12-byte nonce "
        "and 16-byte authentication tag; v1 sidecars separately include HMAC-SHA256 tags. "
        "AES-GCM authenticates the clear header as associated data. The public v1 response "
        "schema remains one decoded bit per sidecar, so multi-byte messages require many "
        "ordered sidecars.",
        "",
        "Hamming(7,4) is applied after encryption. A deterministic control erases the same "
        "single coded position in every seven-bit block; the Hamming decoder restores the "
        "message and exact plaintext. The no-ECC control erases the first record and cannot "
        "reconstruct the stream. This is a synthetic sidecar-erasure channel, not a measured "
        "protein or electron-transfer error process.",
        "",
        "Compression is applied before encryption. The short meaningful message can grow "
        "under zlib; the repeated synthetic sequence shows the compressible control. Random "
        "bytes are included as a non-compressible control. Compression changes are reported "
        "as byte deltas in the JSON result. One v1 artifact cannot hold a full byte; any "
        "multi-byte payload is infeasible as a single artifact and needs at least eight "
        "sidecars per source byte before framing or cryptographic overhead.",
        "",
        "## Example visual",
        "",
        "![1HRC structure with hypothetical virtual sites and AES-GCM sidecar flow](figures/e8-1hrc-encrypted-payload.png)",
        "",
        f"Ciphertext preview for the meaningful message: {result['figure']['ciphertext_preview_hex']}… "
        f"(nonce {result['figure']['nonce_hex']}; key not saved).",
        "",
        "## Limits",
        "",
        "The PDB coordinates come from a real experimentally determined structure, but the "
        "selected Cα anchors are assumptions. The output is an ensemble calculation from a "
        "theoretical Marcus-rate model. The heme Fe is not part of the modeled path. This "
        "software round trip demonstrates use of AES-GCM and sidecar framing under the "
        "declared key assumptions; it does not prove system-level confidentiality, secrecy "
        "of a production key, physical hopping, metal occupancy, protein function, or utility.",
        "",
        "No population sampling intervals are reported for this finite software demonstration. "
        "The source payloads and erasure pattern are fixed, while keys and nonces are freshly "
        "randomized. Sidecar counts stay fixed for each arm, but encrypted bit patterns and "
        "exact serialized JSON byte totals vary between runs; the table records this run.",
        "",
        f"Run cost: {result['allocation']['elapsed_seconds']:.3f} s, "
        f"{result['allocation']['peak_tracemalloc_bytes']} peak traced bytes, "
        f"{result['allocation']['process_peak_rss_bytes']} process peak RSS bytes.",
        "",
        "Reproduce: MPLCONFIGDIR=/tmp/hopid-mpl MPLBACKEND=Agg PYTHONPATH=src "
        "uv run --frozen --group dev python experiments/hopID/ticket-37/run_e8.py",
        "",
        "Results: e8-results.json · frozen protocol at "
        "../../../experiments/hopID/ticket-37/frozen-protocol.json · PDB attribution at "
        "../../../experiments/hopID/ticket-37/inputs/README.md",
    ])
    return "\n".join(lines) + "\n"


def main() -> None:
    OUTPUT.mkdir(parents=True, exist_ok=True)
    result = run_experiment()
    _render_figure(result)
    (OUTPUT / "e8-results.json").write_text(
        json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8"
    )
    (OUTPUT / "e8-results.md").write_text(_render_markdown(result), encoding="utf-8")
    print(json.dumps({
        "cases": len(result["case_results"]),
        "clean_exact_recoveries": result["allocation"]["clean_exact_recoveries"],
        "tamper_rejections": result["allocation"]["tamper_control_rejections"],
        "selected_sites": result["structure"]["selected_sites"],
        "figure": result["figure"]["png"],
    }, indent=2))


if __name__ == "__main__":
    main()
