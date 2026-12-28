# HopID-S evidence guide

The [analysis](analysis.md) records the findings and limits. The numerical
ledgers include unsuccessful writes and omitted challenges. The original
Paper I handoff remains unchanged.

## Reproduction

Run from the repository root with the locked Python 3.12 environment. Set
`PYTHONPATH=src` for the commands below. Output destinations must be new.

| Task | Command |
|---|---|
| Screen the development panel | `python -m markgray.hopID.structural_panel --screen --output NEW.json` |
| Run the selected development protocol | `python -m markgray.hopID.structural_study NEW_DIR --site-policy backbone-clearance-v2 --step 0.04` |
| Repeat the development sweep | `python -m markgray.hopID.structural_benchmark_run NEW.json --site-policy backbone-clearance-v2 --betas 1.1 --steps 0.01 0.02 0.04 0.08 0.12` |
| Run controls on a study | `python -m markgray.hopID.structural_controls_run NEW_DIR/development.json NEW.json` |
| Run the repacking proxy | Add `--repack` to the benchmark command with `--steps 0.04 --betas 1.1` |
| Audit the release | `python -m scripts.hopID_audit_structural_release NEW.json` |
| Verify saved control and contrast tables | `python -m scripts.hopID_verify_structural_tables reports/hopID/structural-watermark` |
| Verify and replay the archive | `python -m markgray.hopID.structural_package replay ARCHIVE.zip` |

The archived release contains the roster and source hashes. The search snapshot
records the query and sampled IDs. Repeating a live RCSB search may return a
different archive snapshot. The original selection used alignment version 1.
The current reservation command defaults to version 2. Use
`--alignment-version v1` to reproduce the original selection rule.

The frozen release command requires a private directory containing
`roster.json`, `search-snapshot.json` and the four accession-named CIF files.
The released `validation/release.json` contains the roster object and
`validation/search-snapshot.json` contains the snapshot. Use an absolute
output path for release. The first release attempt encountered a relative-path
error before scoring.

## Sources and limitations

The development catalogue records input paths, revisions and SHA-256 hashes.
The experimental coordinate records originate from the RCSB Protein Data Bank.
The AI prediction originates from AlphaFold DB, version 6. The release ledger
records URLs and hashes for the four provisional structures. Source terms and
the original deposition records govern reuse.

The study uses heavy atoms and virtual sites. The geometric screen and greedy
repacking proxy have the limitations described in the analysis. The Python
reader guard is intended to prevent accidental access during evaluation and
does not provide an operating-system security boundary.
