# T180 — Authenticated static ET baseline

## Matched comparison

`compare_static_carriers.py` uses the existing message-only static carrier and the new `ETDescriptor` carrier with the same 1JZF host bytes, message frame, message ID, HMAC key, and coordinate hash. The ET record contains the 1JZF Cu–Ru distance at six significant digits and the 3.0 × 10⁶ s⁻¹ crystal rate reported for the matched Ru(tpy)(phen)-His83 construct. Its reverse rate remains explicitly unavailable.

| Measure | Message only | Message + ET descriptors |
|---|---:|---:|
| Wire record bytes | 390 | 526 |
| Additional bytes | — | 136 |
| Message/frame decode | pass | pass |
| Descriptor decode | — | pass |
| Wrong-coordinate rejection | pass | pass |
| Median encode time over 500 runs | 0.0621 ms | 0.0636 ms |
| Median decode time over 500 runs | 0.0620 ms | 0.0638 ms |

Runtime values are local microbenchmarks, not a platform-independent performance claim. The demonstration key is a test key. The static ET payload authenticates a file association and the declared descriptor values. It does not verify that the rate is measured for every coordinate model, nor that the descriptor is a molecular fingerprint.

## Precision and limitations

ET numerical values use six significant digits. The decoder returns a missing reverse rate as `None`, not as zero. The host digest is SHA-256 over the full local 1JZF mmCIF bytes. A changed host fails decoding. Test coverage checks HMAC tampering, descriptor validation, coordinate substitution, and rounded decode behavior.

The new package API is [`et_static_carrier.py`](../../../src/markgray/hopID/et_static_carrier.py). Targeted result: `4 passed` in `tests/test_hopID_static_et_carrier.py`.
