# T135 verification record

## Ledger recount

`history.csv` had 37 data rows before the T61 uncorrected-erasure entry was added. The expected total is therefore 38 data rows (plus the CSV header); the recount found 38 data rows. The T61 E8 entries now retain four distinct outcomes: 18/18 clean recoveries, 12/12 tamper rejections, 12/12 synthetic first-sidecar-loss failures without error correction, and 6/6 Hamming erasure recoveries. The new erasure row is sourced from `e8-audit.json`; it remains separate from T108's 12 non-FEC replay failures.

Every source path referenced by `history.csv` exists, and each row's `source_sha256` matches the SHA-256 of that file. The distinct source files and digests are:

| Source artifact | SHA-256 |
|---|---|
| `reports/hopID/ticket-61/evidence/e8-audit.json` | `3a9a0b34c9243274528931361976bfb70fcfea909b0c3bf27f588485879dc83a` |
| `reports/hopID/ticket-61/evidence/e8-results.json` | `de8f9b10d7d6ab724aebc4b855bbec18ec11fbdfd5b4eaa641fd195a2648cc5f` |
| `reports/hopID/ticket-68/development-comparison-v2.json` | `008db9dc1fb2d4b9e1cf23a7f4a7844cfc88a52c3e0b6db27ffd414ac4808a9d` |
| `reports/hopID/ticket-70/coordinate-carrier-attempts-v2.csv` | `e9aa25d9e056550516d50f796bed6658e89a698e427631e177af62ed78ad0f47` |
| `reports/hopID/ticket-71/attempt-ledger-v2.json` | `606cf52a693e77a491d5f6bc8244698c84817764fbb69b1f279e84db56d45977` |
| `reports/hopID/ticket-98/statistical-audit.md` | `60012064c60f628f034cefeaeeac098638051f9d6ba79966acafdc43955e15c1` |
| `reports/hopID/ticket-108/carrier-comparison.csv` | `b890ffe162a0c32f8185a312ea21c8c25db958a622ad1d0a29507f7179fa44f5` |
| `reports/hopID/ticket-108/component-summary.csv` | `53be2c6db6a53700fbb4eed6789f02bab9a8f970e4dfbc62383ba0343f3fb501` |
| `reports/hopID/ticket-108/e8-replay.csv` | `73280d0161b7c5dc22a5cb545e72f426df4fb47de4af77e212d48f580b45b579` |
| `reports/hopID/ticket-123/replay-output/e4-results.json` | `d72cd793810720d00acd5d6bebfdc28710838d03651610a0e5ff7a14480e8a3f` |
| `reports/hopID/ticket-123/replay-output/temporal-extension-results.json` | `9dae43e1a9f6903803f5cfd5c918c2a7467e54267d82b7226667a86e5258e7ff` |

The recount used only retained artifacts and checked their hashes and CSV rows. No runner, experiment, or outside data was used. The documented T108 carrier comparison discrepancy remains unchanged: the 6PXV row is 1,388,345 bytes, two bytes above the prose maximum of 1,388,343 bytes.
