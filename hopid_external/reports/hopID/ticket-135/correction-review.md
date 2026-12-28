# T135 correction review

**Review date:** 2026-12-22 UTC  
**Reviewer:** integration reviewer, independent of the T135 correction implementer  
**Scope:** recheck the newly added T61 uncorrected first-sidecar-erasure row against the retained source audit; recheck history row totals and every referenced source digest. No study run or outside data was used.

## Checks

- `history.csv` contains 38 data rows.
- The new `E8-T61-UNCORRECTED-ERASURE` row reports 12 attempts, 12 failures, and zero unknown outcomes.
- The row points to `reports/hopID/ticket-61/evidence/e8-audit.json`; the source SHA-256 is `3a9a0b34c9243274528931361976bfb70fcfea909b0c3bf27f588485879dc83a`.
- The source audit reports `uncorrected_erasure_controls` as 12 attempts and 12 failures.
- All 38 ledger rows resolve to existing files and all 11 distinct source-file hashes match.
- The correction keeps the T61 control separate from the analogous 12 T108 replay failures and does not change the T108 first-call/retry distinction or the two-byte carrier discrepancy.

## Replay

From the repository root, the reviewer parsed the CSV and JSON with Python 3's standard library, recomputed each listed SHA-256, and checked the T61 numerator/denominator against `e8-audit.json`. The observed counts and hashes matched. `git diff --check` passed.

**Disposition:** the T61 omission is corrected and the recount criterion is complete. T135 remains open only for shared cycle-plan, lab-notebook, decision-audit, and claim-register updates. T108 and all unrun experiments remain open under their owning tickets.
