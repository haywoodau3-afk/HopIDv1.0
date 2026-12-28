# T135 historical evidence reconciliation

**Basis:** integration baseline `de76cd5`; local T135 branch `codex/hopid-t135`.
**Review mode:** read-only audit of existing ledgers, reports, replay outputs, and retained CSV rows. No study runner, encoder, reader, or experiment was run for T135.
**Reviewers:** ticket implementer; independent second reader; integration reviewer for the T61 correction (see [correction-review.md](correction-review.md)).

## Reconciled record

The ledger in [history.csv](history.csv) records the source path and SHA-256 for each counted row, its denominator basis, and the permitted use. It keeps experimental conditions, host rows, leakage components, controls, and synthetic draws in separate lanes.

| Evidence | Recount from retained rows | Reconciliation and permitted use |
|---|---|---|
| T61 E8 historical result | 18/18 exact clean conditions on one unchanged 1HRC host; 12/12 encrypted tamper rejections; 12/12 synthetic first-sidecar-loss failures without error correction; 6/6 Hamming erasure recoveries | One-host external-sidecar example. The 18 clean conditions do not represent 18 hosts, and the separate erasure controls are synthetic sidecar-loss conditions on that same host. The 53-byte frame uses 424 ordered sidecars; T61's saved accounting is 1,385,718 companion-wire bytes. |
| T108 E8 replay | 18 rows and 18/18 exact clean recoveries; 12/12 tamper rejections; 12 non-FEC first-sidecar-loss failures; 6/6 Hamming cases recover | Separate replay on the same unchanged host with fresh ephemeral values. The meaningful uncompressed case uses 424 sidecars and 1,385,964 bytes, 246 bytes above the historical value. The Hamming rows sum to 1,000 erased sidecars; the 12 non-FEC rows add 12 more. |
| T68 v2 selected comparison | Five host rows in three leakage components. Signed metadata, static response, and HopID each recover 5/5 hosts and 3/3 groups; all 3 groups tie across arms. | Selected development only. The arms have different carrier sizes and costs, so ties do not imply equal cost, advantage, or equivalence. |
| T108 first T68 launch | One recorded 1UBQ signed-metadata reader invocation; outcome unavailable; zero controls reached | Keep a separate unknown outcome. The reader call occurred before `artifact.relative_to(ROOT)` raised during report serialization. Do not call it an exact recovery, decode failure, or a non-invocation. |
| T108 complete retry | Fifteen host-arm rows: each of three arms has 5/5 exact recoveries across 3 groups, all groups tied. Per arm, 30/30 controls rejected and 0/10 false accepts. | The retry uses fresh synthetic material and has its own run ID. It does not replace or resolve the first invocation. T108 remains open. |
| T70 | 128/128 exact, authenticated frame and plaintext recovery; six synthetic control classes total 0/192 false accepts. The noise-only class passed its geometry budget in 32/32 rows and was rejected by the reader. | Positive synthetic protocol feasibility only: fixed constructed 142-point clouds and a 53-byte / 424-bit frame. It is not actual-structure or protein evidence. |
| T71 | One primary pre-screened 2P39 development attempt; 0/1 complete authenticated recovery; four controls, 0/4 false accepts | All four proposed geometry limits failed: aligned RMSD 5.7938 Å vs 0.25 Å; maximum displacement 10.5264 Å vs 0.75 Å; pairwise p95 9.7472 Å vs 0.25 Å; maximum pairwise error 21.0528 Å vs 0.50 Å. The decoder returned no complete frame; authentication was not reached. This is an attempted negative, not a no-run or population estimate. |
| T98 no-run boundary | 0 eligible E12 groups, 0 fresh runs, and 0 committed predictions in reviewed artifacts | A documentary no-run count only. It does not enumerate systems elsewhere and is not zero performance. |
| T123 E4 replay | Nine seeded condition cells; 8,400/8,400 exact draws and 537,600 scalar readings | T123 reports exact match of all scientific JSON fields to the archived output. Draws are conditional on fixed virtual models, not independent systems. |
| T123 temporal replay | Factorial 400/400; separated AABC 600/600; aggregate abstention 12/12 order classes; nonzero-jitter nominal-grid abstention 480/480; eight-scalar prefix abstention 1,200/1,200; pooling within-radius 100/100 | These are distinct seeded synthetic endpoints. State/order fields share the 400 factorial denominator. The full-vector arm recovers 1,200/1,200; future-mutation invariance is 1,200/1,200. T123 records zero scientific-field differences in replay, not an independent-system estimate. |

T68/T108 host-and-group results remain separate from the T61/T108 E8 1HRC demonstration. T61's synthetic uncorrected-erasure controls and T108's replayed non-FEC erasure controls are retained as separate rows with separate source files; neither is merged with tamper rejection. T70's positive synthetic recovery does not turn T71 into a positive coordinate result. T123's fixed-model replays do not contribute biological host, E12, or Q105 denominators.

## Carrier cost reconciliation

The T108 retry CSV has five host rows for each arm. Recounted carrier-only byte ranges are:

| Arm | Replayed carrier bytes across five hosts | Host bytes |
|---|---:|---|
| HopID | 1,386,395–1,388,345 | Charged separately |
| Signed metadata | 816–850 | Charged separately |
| Static response | 341 | Charged separately |

All 15 carriers meet the 1,400,000-byte carrier cap. The arms are therefore not matched for carrier size. T108's prose review reports the HopID maximum as 1,388,343 bytes, while its saved `carrier-comparison.csv` row for 6PXV is 1,388,345 bytes. The ledger retains the row value and flags the two-byte prose/row mismatch here; no source was edited. The reported wire-delta range of -957 to +1,034 bytes matches the five retained HopID rows.

## Source/version register

Each primary evidence row's source digest is repeated in `history.csv`. These supporting audit/replay records establish how the existing rows were reviewed:

| Artifact | SHA-256 |
|---|---|
| `reports/hopID/ticket-68/retrospective-accounting-v1.json` | `369d37968c9a14d46b08e6fecca5e204f717cf8fe8f3eb37c46a833f83b9fc17` |
| `reports/hopID/ticket-98/reproduction-log.md` | `e7e35f2744d2e52e6c03bf5e70fc770dee2ed133fef91a0e3cfd67c6a9c0f4c7` |
| `reports/hopID/ticket-98/statistical-audit.md` | `60012064c60f628f034cefeaeeac098638051f9d6ba79966acafdc43955e15c1` |
| `reports/hopID/ticket-98/claim-register.csv` | `2741efabdd9cbfe9e51147385257f805262e88ff283a8c539b085958d2be684e` |
| `reports/hopID/ticket-108/replay-review.md` | `c7587f9ca8a47181f90c25ee3e14ab48e718a247bc1921e0fa3a722e3fa73887` |
| `reports/hopID/ticket-108/component-summary.csv` | `53be2c6db6a53700fbb4eed6789f02bab9a8f970e4dfbc62383ba0343f3fb501` |
| `reports/hopID/ticket-108/e8-replay.csv` | `73280d0161b7c5dc22a5cb545e72f426df4fb47de4af77e212d48f580b45b579` |
| `reports/hopID/ticket-123/replay-log.md` | `a6c9383bfb2a2d04e87d97c4ac82453ad4d64b816ca7c469a6334aa34effd49e` |
| `reports/hopID/ticket-123/science-diff.csv` | `62ba5f755e6075bcd64d6392f7793557e96a03877700abdae1304c0295c9d1f8` |
| `reports/hopID/ticket-123/environment-lock.json` | `aadb403259db7261ed18db145f92a10bf4777c7767ca801229b21ea55c25a991` |
| `reports/hopID/ticket-123/replay-output/e4-seed-ledger.json` | `576318f2f394ceca6c158f44777ba52fbf2181e86634c8d0c2f3c961280803ed` |
| `reports/hopID/ticket-123/replay-output/temporal-extension-seed-ledger.json` | `80aeb90ba166bc4bfa9ebff481bf4a35edd671f5a3995c534be98caafb480177` |

T98's documented T75 README digest mismatch is not repaired here: its frozen pre-visualization source snapshot matches the frozen digest, while the current T71 README includes a later visualization section. The attempt ledger and T71 outcome remain unchanged.

## Verification record

Expected and observed results matched for the requested row counts; the row totals and current source SHA-256 list are recorded in [verification.md](verification.md). The recount read existing JSON/CSV rows and T123 replay summaries; it did not invoke study runners or recreate missing attempt outputs. SHA-256 values were computed against the checked-in source files. T98's reproduction log independently records matching T68/T70/T71 denominators and its documentary validators; T123's replay log records exact scientific-field comparison and the source-tree import issue encountered when replaying from the T100 archive.

Review trail used: read-only parsing/recount of the named rows, `shasum -a 256` on the listed artifacts, then manual comparison to T98/T108/T123 review summaries. The initial independent second-reader review found the omitted T61 12/12 uncorrected-erasure condition. This revision adds the row and updates the T61 summary; the integration correction review independently rechecked the row, all ledger hashes, and the 38-row total. This review does not close any experiment or grant any sample access.

## Remaining limitations and next decision

- T108 needs its own frozen protocol revision and review to say how an invocation with an unavailable outcome is handled and whether a later run can count toward ticket completion. Keep the original outcome unknown and the retry separate in any revision.
- T70's fixed synthetic construction and T71's single pre-screened development negative cannot supply a general coordinate-only conclusion.
- T68 is selected development evidence with three leakage components; the tied outcomes do not establish equivalence, and the arms have unequal carrier costs.
- T123 replay is deterministic finite synthetic evidence. Locked scientific-field equality does not make the draws independent biological systems.
- Shared cycle-plan, notebook, decision-audit, and claim-register updates remain outstanding for T135.
