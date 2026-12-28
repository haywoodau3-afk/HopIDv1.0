# T162 transport amendment v2 · matched static companion

**Reason:** the T157 v1 design froze the E8 message/host matrix, while T162 acceptance also requires a fresh matched static carrier. The first v1 E8 wave has already been inspected and is preserved in `transport-attempts.csv` and `transport-summary.json`. It is not replaced or pooled with the new comparison.

## New frozen work

Run a second set of 25 message-host pairs using the same five 14-byte messages and five prior-exposed T68 development structures. For each pair, create one fresh AES-256-GCM logical frame and carry those identical bytes through both E8 one-bit sidecars and a compact static companion. The static envelope records the same frame as hex, host SHA-256 and message ID, with one HMAC-SHA256 over its canonical envelope. Both carriers receive the same plaintext, nonce, ciphertext, GCM tag, host bytes, AES key and HMAC key within a pair. Each attempt gets a fresh unique nonce. No key or nonce is stored.

Run three controls per carrier: a wrong HMAC key, a mismatched host, and a missing record/frame. Keep sidecar count, JSON carrier bytes, outer framing and host-PDB bytes disjoint in the cost ledger. Both arms are external companions over unchanged structures. The static carrier has no kinetic estimate and does not claim to reproduce the historical T68 static-response method.

## Interpretation and replacement rule

The new 25 pairs are additive exploratory comparisons prompted by a ticket acceptance gap. They do not replace the v1 E8 attempts. Do not interpret 25 message-host pairs as 25 independent proteins; all host files were previously exposed in T63/T68 development. A failed assignment remains failed and is not replaced. A successful static companion is a rate-independent transport baseline only for the declared frame, HMAC, host binding and local implementation. It does not measure a scientific advantage of E8.

## Freeze

`transport-freeze-v2.json` fingerprints this amendment, its runner, static-carrier implementation, T157 v1 manifest and the E8 implementation inputs before the new paired outcomes are generated. Any implementation change after that freeze requires a new version and preserves the current attempts.
