# HopID ticket 61 · E8 preservation

**Outcome:** the historical E8 record is archived and reconciled. T61's first fresh-key attempt stopped before Python because locked `scipy==1.18.1` was not cached; T76 later replayed the packaged runner successfully under cached locked Python 3.12.

The unchanged PDB input is 111,213 bytes with SHA-256 `7d2156aa30fa67f181f5bd283ed49c1a69941fa231c04a23e7f1c9bb7078fc0c`. T61 compared its two stored copies byte-for-byte; the duplicate replay copy has since been removed, and the launcher now passes the canonical evidence bytes to the frozen runner. The meaningful, uncompressed AES-GCM case uses 424 sidecars and 1,385,718 companion-wire bytes (1,384,838 sidecar-object bytes + 880 envelope bytes). Sending the PDB too totals 1,496,931 bytes.

The recorded 18 conditions report 18/18 exact clean recoveries, 12/12 encrypted tamper rejections, 12/12 first-sidecar failures without ECC, and 6/6 exact Hamming recoveries with one erasure per block. These are conditions on one host, not independent structures. All original keys were ephemeral and are unavailable.

## Commands

From `replay/`, with the archived `uv.lock` dependencies available:

```sh
MPLCONFIGDIR=/tmp/hopid-mpl MPLBACKEND=Agg uv run --frozen --group dev python run_e8_replay.py
```

T76 ran this replay from a fresh extraction with cached CPython 3.12.16 and fresh ephemeral keys: 18/18 clean exact recoveries and 12/12 encrypted tamper rejections. The output was kept separate from the historical E8 record; see the [T76 replay log](../ticket-76/replay-results.md).

From this ticket directory:

```sh
python3.12 -m unittest discover -s tests -v
python3.12 reconcile.py
python3.12 build_figure.py
swift replay/render_svg_macos.swift figure/hopid-nature-toc-seven-panel.svg figure/hopid-nature-toc-seven-panel.png
```

## Files

- [`lead.md`](lead.md) — draft first-paper lead.
- [`reconciliation.md`](reconciliation.md) — full 18-case byte ledger, controls and claim boundaries.
- [`audit-proposal.md`](audit-proposal.md) — wording for later shared-audit consolidation.
- [`replay/README.md`](replay/README.md) — archived fresh-key replay bundle and environment requirement.
- [`evidence/e8-audit.json`](evidence/e8-audit.json) — machine-readable reconciliation.
- [`evidence/archive-integrity.json`](evidence/archive-integrity.json) — match of archived input/source files to the recorded provenance hashes.
- [`figure/hopid-nature-toc-seven-panel.svg`](figure/hopid-nature-toc-seven-panel.svg) and [`PNG`](figure/hopid-nature-toc-seven-panel.png) — corrected figure with explicit stream and paired-package costs.

The result remains a paired external-sidecar demonstration. It does not show coordinate-only recovery, physical electron transfer, metal assignment, biological utility or system-level confidentiality. Complete removal of companions leaves no frame bits by the frozen format; the historical record contains no raw sidecar spool for a separate all-removed decrypt run.
