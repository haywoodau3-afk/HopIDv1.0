# HopID-S ticket outcomes

| Ticket | Outcome | Evidence |
|---|---|---|
| 01 Panel | Completed with limits | [Input mapping and protected sites](panel-inventory.json) |
| 02 Holdouts | Provisional | [Reservation commitment](validation-reservation.json), [audit](validation/post-release-audit.json) |
| 03 Torsions | Completed with limits | [Torsion ledger](torsion-trials.jsonl), heuristic heavy-atom validation |
| 04 Distance | Completed | [Development trials](development-final/development.json), [validation trials](validation/study/development.json) |
| 05 Multihop | Completed | Same ledgers, route measurements and blind reads |
| 06 Payloads | Completed with limits | Two 1HRC bytes recovered, other patterns and capacity failures recorded |
| 07 Controls | Completed | [Development controls](development-v2/controls-challenges.json), [validation controls](validation/controls.json) |
| 08 Exchange | Completed | Paired coordinate exchange and precision challenges in the control ledgers |
| 09 Stress | Completed with limits | Noise sweeps and [greedy repacking proxy](benchmark-repacking.json) |
| 10 Comparison | Completed with limits | [Matched benchmark](benchmark-final.json), [validation benchmark](validation/benchmark.json); insufficient common support |
| 11 Validation | Exploratory | [Freeze](protocol-freeze.json), [release](validation/release.json); independence remains unverified |
| 12 Replay | Completed | [Table replay](table-replay.json) and evidence archive integrity and coordinate replay |

The study reports virtual geometry descriptors. Experimental ET validation,
biological function and secure authentication remain unestablished.
