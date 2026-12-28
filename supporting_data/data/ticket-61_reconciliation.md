# E8 reconciliation · ticket 61

## Result

The frozen E8 record contains 18 software conditions on one unchanged experimental host: three fixed payload classes × three carrier arms × two compression settings. All 18 recorded clean reads recovered the exact source bytes. This is one finite host demonstration; the 18 conditions are not 18 independent structures.

Across the 12 encrypted cases, all 12 tampered-ciphertext controls were rejected. The 12 no-error-correction cases each lost the first sidecar and failed reconstruction/decryption. The six Hamming(7,4) cases erased one coded position per block and all six recovered exactly; the recorded erased-sidecar totals sum to 1,000. The result record reports no population confidence interval.

## Complete byte ledger

`Logical frame` is the binary payload frame. `Sidecar objects` is the sum of compact serialized JSON sidecar objects, including the 64 ASCII hex characters of each HMAC field. `Envelope` is the remainder of the complete JSONL wire serialization after subtracting those exact object bytes; it includes the clear header, container syntax and newline. `Wire` = `Sidecar objects` + `Envelope`. `HMAC binary` and `Crypto overhead` are informational subcounts and are already represented within the transmitted serialization: do not add them again.

| Payload | Arm | Compression | Net B | Pre-encryption B | Logical frame B | Sidecars | Parity bits | Sidecar objects B | Envelope B | HMAC binary B | Crypto overhead B | Wire B | Clean recovery | Erasure control |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---|
| compressible | aes_gcm | none | 128 | 128 | 168 | 1344 | 0 | 4,386,324 | 1,808 | 43,008 | 43,036 | 4,388,132 | exact | first record lost; failed |
| compressible | aes_gcm | zlib-9 | 128 | 25 | 65 | 520 | 0 | 1,696,214 | 981 | 16,640 | 16,668 | 1,697,195 | exact | first record lost; failed |
| compressible | aes_gcm_hamming74 | none | 128 | 128 | 168 | 2352 | 1008 | 7,676,518 | 2,833 | 75,264 | 75,292 | 7,679,351 | exact | 336 lost; exact=true |
| compressible | aes_gcm_hamming74 | zlib-9 | 128 | 25 | 65 | 910 | 390 | 2,971,060 | 1,388 | 29,120 | 29,148 | 2,972,448 | exact | 130 lost; exact=true |
| compressible | plaintext | none | 128 | 128 | 140 | 1120 | 0 | 3,663,716 | 1,584 | 35,840 | 35,840 | 3,665,300 | exact | first record lost; failed |
| compressible | plaintext | zlib-9 | 128 | 25 | 37 | 296 | 0 | 966,964 | 757 | 9,472 | 9,472 | 967,721 | exact | first record lost; failed |
| meaningful | aes_gcm | none | 13 | 13 | 53 | 424 | 0 | 1,384,838 | 880 | 13,568 | 13,596 | 1,385,718 | exact | first record lost; failed |
| meaningful | aes_gcm | zlib-9 | 13 | 21 | 61 | 488 | 0 | 1,592,340 | 946 | 15,616 | 15,644 | 1,593,286 | exact | first record lost; failed |
| meaningful | aes_gcm_hamming74 | none | 13 | 13 | 53 | 742 | 318 | 2,423,856 | 1,215 | 23,744 | 23,772 | 2,425,071 | exact | 106 lost; exact=true |
| meaningful | aes_gcm_hamming74 | zlib-9 | 13 | 21 | 61 | 854 | 366 | 2,788,440 | 1,329 | 27,328 | 27,356 | 2,789,769 | exact | 122 lost; exact=true |
| meaningful | plaintext | none | 13 | 13 | 25 | 200 | 0 | 654,932 | 656 | 6,400 | 6,400 | 655,588 | exact | first record lost; failed |
| meaningful | plaintext | zlib-9 | 13 | 21 | 33 | 264 | 0 | 863,746 | 722 | 8,448 | 8,448 | 864,468 | exact | first record lost; failed |
| random | aes_gcm | none | 32 | 32 | 72 | 576 | 0 | 1,880,146 | 1,028 | 18,432 | 18,460 | 1,881,174 | exact | first record lost; failed |
| random | aes_gcm | zlib-9 | 32 | 41 | 81 | 648 | 0 | 2,117,204 | 1,102 | 20,736 | 20,764 | 2,118,306 | exact | first record lost; failed |
| random | aes_gcm_hamming74 | none | 32 | 32 | 72 | 1008 | 432 | 3,290,768 | 1,478 | 32,256 | 32,284 | 3,292,246 | exact | 144 lost; exact=true |
| random | aes_gcm_hamming74 | zlib-9 | 32 | 41 | 81 | 1134 | 486 | 3,700,474 | 1,606 | 36,288 | 36,316 | 3,702,080 | exact | 162 lost; exact=true |
| random | plaintext | none | 32 | 32 | 44 | 352 | 0 | 1,149,994 | 804 | 11,264 | 11,264 | 1,150,798 | exact | first record lost; failed |
| random | plaintext | zlib-9 | 32 | 41 | 53 | 424 | 0 | 1,384,100 | 878 | 13,568 | 13,568 | 1,384,978 | exact | first record lost; failed |

The E8 source host is 111,213 bytes, SHA-256 `7d2156aa30fa67f181f5bd283ed49c1a69941fa231c04a23e7f1c9bb7078fc0c`. The baseline `Wire` column is the companion stream only. If the unchanged PDB must also be sent, add 111,213 bytes; for the meaningful AES-GCM/no-compression case the resulting pair is 1,496,931 bytes.

## Meaningful message frame

The source UTF-8 message `MEET AT 09:30` is 13 bytes (104 net bits). The uncompressed encrypted binary frame is 53 bytes: 12-byte `HOPID-E8-v1
` marker + 12-byte nonce + 13-byte AES-GCM ciphertext + 16-byte GCM tag. At one decoded bit per sidecar, this is 424 ordered sidecars and 424 gross carrier bits. In the recorded run, sidecar JSON objects cost 1,384,838 bytes and the outer envelope costs 880 bytes, for 1,385,718 companion-wire bytes. The binary HMAC values total 13,568 bytes; their 64-character hexadecimal representation is 27,136 bytes already inside the sidecar-object cost. The 12-byte nonce and 16-byte GCM tag are already inside the binary logical frame, so they are not additional wire-cost rows.

The clear canonical metadata header is AES-GCM associated data and is carried in the envelope. It is counted in the 880-byte envelope residual. The PDB host is not part of `Wire` because E8 pairs a separate sidecar stream with an unchanged host.

## Companion removal

The frozen protocol defines the carrier as external ordered sidecars, each carrying one decoded bit. The meaningful encrypted frame requires 424 sidecars. With all companions removed, zero encoded bits remain; there is no frame to reconstruct or authenticate, so exact message recovery is unavailable from the paired artifact. This is a framing consequence recorded in `e8-audit.json`. The historical results did not save raw sidecar records, so a separate all-sidecars-removed decrypt execution was not observed. The executed frozen controls cover one-sidecar erasure in all 12 non-Hamming cases (all fail) and one erasure per Hamming block in six cases (all recover).

## Replay and limits

The archived replay inputs and code are under [`replay/`](replay/README.md); baseline frozen outputs are under [`evidence/`](evidence/). The original run used a fresh ephemeral AES key, a distinct 12-byte nonce per encrypted case and a separate ephemeral HMAC key; none are in the archive. The reproducible command is listed in `replay/README.md`. The replay command was attempted for this ticket but did not start the Python runner: the locked SciPy wheel (`scipy==1.18.1`, CPython 3.12 arm64) was absent from the local cache and network access is disabled. Therefore the archived JSON is the historical result; this ticket does not claim a newly executed fresh-key replay.

The structure is an experimental 1HRC X-ray structure. The Cα positions at A:CA:62 and A:CA:65 are hypothetical virtual anchors, 5.0231969 Å apart. The calculation is a modeled two-state Marcus response. This paired external-carrier result does not establish coordinate-only recovery, physical electron transfer, metal assignment, biological utility or system-level confidentiality.
