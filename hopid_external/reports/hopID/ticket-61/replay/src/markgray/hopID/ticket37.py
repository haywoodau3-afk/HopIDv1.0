"""E8 payload framing helpers built on AES-GCM and public v1 sidecars."""

from __future__ import annotations

from cryptography.exceptions import InvalidTag
from cryptography.hazmat.primitives.ciphers.aead import AESGCM


def aes_gcm_encrypt(plaintext: bytes, *, key: bytes, nonce: bytes, aad: bytes) -> bytes:
    """Return AES-256-GCM ciphertext followed by its 16-byte authentication tag."""
    if not isinstance(plaintext, bytes) or not isinstance(aad, bytes):
        raise TypeError("plaintext and AAD must be bytes")
    if not isinstance(key, bytes) or len(key) != 32:
        raise ValueError("AES-256-GCM key must be exactly 32 bytes")
    if not isinstance(nonce, bytes) or len(nonce) != 12:
        raise ValueError("AES-GCM nonce must be exactly 12 bytes")
    return AESGCM(key).encrypt(nonce, plaintext, aad)


def aes_gcm_decrypt(ciphertext_and_tag: bytes, *, key: bytes, nonce: bytes, aad: bytes) -> bytes:
    """Decrypt and authenticate one AES-256-GCM message."""
    if not isinstance(ciphertext_and_tag, bytes) or not isinstance(aad, bytes):
        raise TypeError("ciphertext and AAD must be bytes")
    if not isinstance(key, bytes) or len(key) != 32:
        raise ValueError("AES-256-GCM key must be exactly 32 bytes")
    if not isinstance(nonce, bytes) or len(nonce) != 12:
        raise ValueError("AES-GCM nonce must be exactly 12 bytes")
    try:
        return AESGCM(key).decrypt(nonce, ciphertext_and_tag, aad)
    except InvalidTag as error:
        raise ValueError("AES-GCM authentication failed") from error


def _encode_nibble(nibble: str) -> str:
    d1, d2, d3, d4 = (int(bit) for bit in nibble)
    p1 = d1 ^ d2 ^ d4
    p2 = d1 ^ d3 ^ d4
    p3 = d2 ^ d3 ^ d4
    return "".join(str(bit) for bit in (p1, p2, d1, p3, d2, d3, d4))


def hamming74_encode(data_bits: str) -> tuple[str, dict[str, int]]:
    """Encode bits with systematic Hamming(7,4), padding the last nibble with zeros."""
    if not isinstance(data_bits, str) or any(bit not in "01" for bit in data_bits):
        raise ValueError("data_bits must be a string containing only 0 and 1")
    padding = (-len(data_bits)) % 4
    padded = data_bits + ("0" * padding)
    encoded = "".join(_encode_nibble(padded[offset:offset + 4])
                      for offset in range(0, len(padded), 4))
    return encoded, {
        "data_bits": len(data_bits),
        "padded_data_bits": len(padded),
        "padding_bits": padding,
        "encoded_bits": len(encoded),
        "parity_bits": len(encoded) - len(padded),
    }


def hamming74_decode(observed_bits: str, *, data_bit_length: int) -> str:
    """Decode with known erasures marked ``?``; ambiguous blocks are rejected."""
    if not isinstance(observed_bits, str) or any(bit not in "01?" for bit in observed_bits):
        raise ValueError("observed_bits must contain only 0, 1, and ? erasure markers")
    if len(observed_bits) % 7:
        raise ValueError("uncorrectable Hamming(7,4) stream length")
    if not isinstance(data_bit_length, int) or not 0 <= data_bit_length <= (len(observed_bits) // 7) * 4:
        raise ValueError("data_bit_length is outside the decoded stream")

    decoded = []
    for offset in range(0, len(observed_bits), 7):
        observed = observed_bits[offset:offset + 7]
        matches = []
        for value in range(16):
            nibble = f"{value:04b}"
            candidate = _encode_nibble(nibble)
            if all(seen == "?" or seen == expected
                   for seen, expected in zip(observed, candidate, strict=True)):
                matches.append(nibble)
        if len(matches) != 1:
            raise ValueError("uncorrectable Hamming(7,4) erasure pattern")
        decoded.append(matches[0])
    return "".join(decoded)[:data_bit_length]


def size_ledger(
    *,
    net_payload_bits: int,
    encoded_payload_bits: int,
    nonce_bytes: int,
    tag_bytes: int,
    parity_bits: int,
    padding_bits: int,
    hmac_bytes: int,
    sidecar_bytes: int,
    frame_bytes: int,
) -> dict[str, int]:
    """Return disjoint semantic, code, crypto, and complete JSON-line costs.

    ``sidecar_bytes`` is the actual sum of compact v1 sidecar JSON objects and
    already includes the 64-character hexadecimal HMAC field. ``hmac_bytes``
    is the binary HMAC-SHA256 tag size, shown separately as a cryptographic
    component and not added a second time to the wire total.
    """
    values = (net_payload_bits, encoded_payload_bits, nonce_bytes, tag_bytes,
              parity_bits, padding_bits, hmac_bytes, sidecar_bytes, frame_bytes)
    if any(not isinstance(value, int) or value < 0 for value in values):
        raise ValueError("size ledger inputs must be nonnegative integers")
    transmitted_bytes = sidecar_bytes + frame_bytes
    return {
        "net_payload_bits": net_payload_bits,
        "net_payload_bytes_ceil": (net_payload_bits + 7) // 8,
        "encoded_payload_bits": encoded_payload_bits,
        "nonce_bytes": nonce_bytes,
        "tag_bytes": tag_bytes,
        "hmac_binary_bytes": hmac_bytes,
        "cryptographic_overhead_bytes": nonce_bytes + tag_bytes + hmac_bytes,
        "parity_bits": parity_bits,
        "padding_bits": padding_bits,
        "sidecar_bytes": sidecar_bytes,
        "frame_bytes": frame_bytes,
        "transmitted_bits": transmitted_bytes * 8,
        "transmitted_bytes": transmitted_bytes,
    }
