# T163 · Independent replay log

- **Replay command:** `/private/tmp/hopid-e8-ticket153-venv/bin/python reports/hopID/ticket-163/independent_replay.py`
- **Audit type:** separate standard-library formula implementation and retained-ledger recount; no production writer or reader imports.
- **Reviewer/operator:** Codex implementation agent; the separate arithmetic/ledger audit is documented here and is not an external or human review.
- **Result:** 19/19 checks passed. Full detail is in `replay-spot-checks.json`.
- **Checks:** T155 reference cases; all T159 plotted occupancies, scaled-trace collision and view flags; unique T160/T161 keys and saved decisions; all 320 paired-discordance cells; all 320 sensitivity cells and conditional Wilson intervals; all 320 template cells; all 16 one-factor controls; Figure 2A/2B source tables; four aggregate reader costs; eight T162 reader-summary rows; T162 v1/v2 recoveries and controls; both freeze digests; T154 source digests.
- **Independence achieved:** independent arithmetic and ledger validation. This is not a new scientific replicate, independent host sample, or independent implementation of every reader algorithm.
- **Access and secret review:** retained inputs are synthetic ledgers and public development PDBs. Keys were not saved. No protected cohort was opened.
- **Known provenance limitation:** T158's analysis-source-deviation.md documents the T157 runner-hash gap and regenerated seeded outputs after a view-flag correction. It remains visible and is not backfilled.
