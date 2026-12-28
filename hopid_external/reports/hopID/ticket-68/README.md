# HopID ticket 68 · Paired carrier comparison evidence

**Current revision:** frozen selected-panel development comparison 2.0.0. The original v1 result remains preserved as exploratory evidence.

**Outcome:** five selected T63 host attempts completed across signed metadata, static response, and HopID response; all 15 arm attempts recovered exactly.

**Scope:** three T63 leakage components and five selected development structures. This is not held-out validation and cannot support a population or generalization claim.

**Bounded conclusion:** HopID showed no exact-recovery advantage on this selected panel: every arm recovered every host exactly, and all three leakage components tied across arms. HopID's serialized carriers were larger and its mean encode and verify/decode times were longer in this run. This does not establish equivalence or a broader comparative advantage; the realized carrier sizes were unequal, and the panel was not held out.

## Frozen selected-panel development comparison v2

[`development-protocol-v2.json`](development-protocol-v2.json) was committed before the v2 carrier trials. It fixes the three T63 components: `core-controls` (1UBQ, 1HRC), `lung-egfr-tp53-context` (1TSR, 4ZAU), and `insulin-receptor-cross-disease` (6PXV). One fresh 13-byte message and exact 53-byte frame was used per component and shared across that component's hosts and all three arms. The p53 and EGFR structures remain in one group as required by T63. All five original RCSB `.pdb` downloads are retained with hashes, CC0-1.0 references, and URLs in the protocol.

V2 set one common carrier ceiling of **1,400,000 bytes** before any trial. The report and per-host attempt files are in [`development-comparison-v2.json`](development-comparison-v2.json) and `fixtures/development-v2/`. All 15 clean arm attempts authenticated and recovered the exact message. Each of the three selected leakage groups was a three-arm exact-recovery tie. The exact two-sided 95% Clopper-Pearson interval is 0.2924–1.0000 for each arm's 3/3 selected-group recovery; it is descriptive for these three T63 components, not a population interval.

| Arm | Carrier bytes by host (1UBQ, 1HRC, 1TSR, 4ZAU, 6PXV) | Host + carrier bytes in the same order | Mean encode seconds | Mean verify/decode seconds | Exact recovery |
| --- | --- | --- | ---: | ---: | ---: |
| Signed metadata | 816, 816, 834, 834, 850 | 79,386; 112,029; 527,253; 405,591; 1,648,390 | 0.005840 | 0.005790 | 5/5 hosts; 3/3 groups |
| Static response | 341, 341, 341, 341, 341 | 78,911; 111,554; 526,760; 405,098; 1,647,881 | 0.000197 | 0.000200 | 5/5 hosts; 3/3 groups |
| HopID response | 1,387,309; 1,385,493; 1,388,397; 1,389,245; 1,388,257 | 1,465,879; 1,496,706; 1,914,816; 1,794,002; 3,035,797 | 0.014347 | 0.042932 | 5/5 hosts; 3/3 groups |

Every emitted carrier was below the 1,400,000-byte cap. HopID carrier sizes ranged from 1,385,493 to 1,389,245 bytes. The host is charged separately and each paired package is reported as host plus carrier; realized carrier sizes remain unequal. All six controls rejected on every host-arm attempt (30 per arm), with zero false accepts in 10 wrong-key or unmarked-host attempts per arm. No host or arm failed. Exact carrier sizes, package sizes, per-host timings, recoveries, fidelity, controls, and attempt artifacts remain in the JSON report.

Run the frozen v2 comparison with the nested T61 replay environment:

```sh
uv run --project reports/hopID/ticket-61/replay --frozen --group dev python reports/hopID/ticket-68/run_development_comparison_v2.py
PYTHONDONTWRITEBYTECODE=1 python reports/hopID/ticket-68/validate_multihost.py
```

### Exploratory v1 run

[`development-comparison-v1.json`](development-comparison-v1.json) remains a one-host exploratory run on 1HRC. It used the old 1,385,718-byte ceiling and HopID exceeded it by 841 bytes. V1 is not the frozen v2 comparison and does not supply a second independent host or group.

The original v1 protocol, report, fixtures, and historical no-run accounting below are retained unchanged.

## Frozen development protocol

[`development-protocol-v1.json`](development-protocol-v1.json) freezes the 1-pair run. All three arms receive the same host bytes, the same 53-byte AES-256-GCM frame, the same 32-byte recipient key, and the same arm-independent associated data. The frame contains the 12-byte `HOPID-E8-v1` marker, a 12-byte nonce, 13 bytes of ciphertext, and a 16-byte GCM tag. The development inputs, including disposable synthetic keys and plaintext, are retained in `fixtures/development-v1/private-development-inputs-v1.json`; those values are not production credentials.

- **Signed metadata:** T64 v1 Ed25519 manifest binds the exact host and frame digests; the reader verifies it through T65 `verify_offline` before decrypting the frame.
- **Static response:** versioned canonical JSON carries the frame and host digest, authenticated with HMAC-SHA256.
- **HopID response:** the T61 E8 v1 reader encodes every bit of the same frame as an ordered response sidecar. It uses no compression or FEC.

The recipient key is common. Static and HopID share the same pre-provisioned 32-byte HMAC key; the signed arm has a separately provisioned Ed25519 trust record. Those setup costs are recorded outside the carrier-wire totals.

## Observed pilot

The retained record is [`development-comparison-v1.json`](development-comparison-v1.json). It records a 1/1 exact-recovery tie: all three arms verified the host binding, decrypted the shared frame, and reproduced every expected plaintext byte. This is a descriptive tie for one synthetic pair.

| Arm | Complete carrier bytes | Host + carrier bytes | Encode seconds | Verify and decode seconds | Exact recovery |
| --- | ---: | ---: | ---: | ---: | ---: |
| Signed metadata | 790 | 112,003 | 0.005092 | 0.005771 | 1/1 |
| Static response | 341 | 111,554 | 0.000067 | 0.000094 | 1/1 |
| HopID response | 1,386,559 | 1,497,772 | 0.015051 | 0.023441 | 1/1 |

The same historical candidate ceiling of 1,385,718 carrier bytes was applied to each arm. The HopID carrier exceeded it by 841 bytes; the signed and static carriers remained below it. The realized budgets are therefore unequal and the result is descriptive only. The 111,213-byte common host is reported separately and added to each carrier for the package totals above.

The report records zero false accepts in 6 wrong-key or unmarked-host attempts (0/2 per arm). Each arm rejected all six required negative controls: full carrier loss, frame bit-0 erasure, GCM-tag bit corruption, arm-authentication corruption, wrong recipient key, and the same carrier with an unmarked host.

The bit-0 erasure is native for HopID, which loses sidecar 0. Signed metadata and static response carry byte strings rather than individual symbols; their adapters mark the frame field or companion unavailable, and each rejects before recovery. That injection is reported explicitly and is not a matched physical loss channel. For the GCM-tag-bit control, byte 52 bit 7 is flipped and each outer carrier is validly re-authenticated; this isolates the common AES-GCM check from the separate outer-authentication-corruption control.

Timings were measured on Python 3.12.16, arm64 macOS, OpenSSL 3.6.3. Common key/frame and trust setup were excluded from each arm identically; T64 signing is included in signed-arm encoding time. One pair on one host supplies no population confidence interval. The observed 1/1 tie, unequal budgets, sizes, and timings do not establish comparative or population advantage.

## Historical no-run accounting

[`retrospective-accounting-v1.json`](retrospective-accounting-v1.json), [`comparison-config-v1.json`](comparison-config-v1.json), and [`validate_comparison.py`](validate_comparison.py) preserve the earlier archival no-run assessment. That record correctly states that the checked-in historical T61 results lack raw sidecar records and that T64/T65 had not yet been wired into a same-frame carrier runner. The new development pilot supplies those software interfaces and a fresh development record; it does not promote the historical T61 aggregate into paired evidence or change the archival numbers.

The historical uncompressed E8 example carries a 53-byte frame in 424 one-bit sidecars. Its 1,385,718-byte companion total remains a candidate budget reference. The historical 18/18 clean conditions and 7.643971959-second aggregate are one-host retrospective evidence, not per-arm measurements from this pilot.

## Replay and validation

Run the development comparison from the repository root with the nested T61 replay project:

```sh
uv run --project reports/hopID/ticket-61/replay python reports/hopID/ticket-68/run_development_comparison.py
```

That command generates fresh random development inputs and replaces the retained development fixtures and report. Validate the committed report and both accounting records with:

```sh
PYTHONDONTWRITEBYTECODE=1 python reports/hopID/ticket-68/validate_development.py
PYTHONDONTWRITEBYTECODE=1 python reports/hopID/ticket-68/validate_comparison.py
PYTHONDONTWRITEBYTECODE=1 python -m unittest discover -s tests -p 'test_hopID_ticket68*.py' -v
```

The development validator checks the frozen protocol and source digests, retained carrier sizes and hashes, shared frame and plaintext identity, denominators, controls, false accepts, setup accounting, and the absence of a population interval. It does not convert the one-pair development result into a general comparative claim.
