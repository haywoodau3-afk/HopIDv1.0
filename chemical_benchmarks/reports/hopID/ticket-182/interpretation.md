# T182 — Compact kinetic parameter storage

## Reproducible task

[`compare_kinetic_storage.py`](compare_kinetic_storage.py) compares an authenticated record holding (p_0,k_f,k_r) with an authenticated record holding sampled occupancy values. Both arms use the same message frame, message ID, host file digest, HMAC key, and six-significant-digit precision. The numerical case is an illustrative asymmetric two-state model. Its rates are synthetic and are not assigned to the PDB structure used for the host-binding demonstration.

## Storage and reconstruction

| Trace samples | Compact parameter record | Full sampled trace | Trace extra bytes | Maximum compact-vs-trace response error |
|---:|---:|---:|---:|---:|
| 10 | 528 B | 645 B | 117 B | 6.63 × 10⁻⁷ |
| 50 | 528 B | 1,506 B | 978 B | 7.10 × 10⁻⁷ |
| 200 | 528 B | 4,683 B | 4,155 B | 7.38 × 10⁻⁷ |

The independently recovered compact parameters differ from the unrounded inputs by at most 2.0 × 10⁻⁶ in native units. Fitting the decoded, six-digit full traces gives absolute (p_0,k_f,k_r) errors of:

| Samples | Δp₀ | Δk_f (s⁻¹) | Δk_r (s⁻¹) |
|---:|---:|---:|---:|
| 10 | 4.39 × 10⁻⁹ | 2.87 × 10⁻⁵ | 5.68 × 10⁻⁵ |
| 50 | 1.22 × 10⁻⁷ | 2.98 × 10⁻⁶ | 5.52 × 10⁻⁶ |
| 200 | 5.49 × 10⁻⁸ | 4.43 × 10⁻⁶ | 9.15 × 10⁻⁶ |

Both carriers recover the message. The compact record can reconstruct a sampled response when the caller supplies physical sample times. The trace record contains those observations and does not directly store a kinetic model.

## Runtime and failure conditions

Across 500 local encode/decode repetitions for a 50-sample trace, median compact-record times were 0.0640 ms encode and 0.0642 ms decode. Full-trace times were 0.0922 ms encode and 0.0785 ms decode. These timings cover local Python and HMAC work only.

The decoder rejects changed host bytes, failed HMACs, invalid frames, unsupported schema or precision, non-increasing/negative times, out-of-range occupancies, nonfinite values, and nonidentifiable zero-rate parameter pairs. The implementation is in [`kinetic_carrier.py`](../../../src/markgray/hopID/kinetic_carrier.py). Targeted result: `4 passed` in `tests/test_hopID_kinetic_carrier.py`.
