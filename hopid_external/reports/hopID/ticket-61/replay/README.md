# Archived E8 replay bundle

This folder contains the historical E8 runner and the minimal code/configuration it imports. The runner, protocol and three linked source modules match the provenance hashes recorded with the E8 result. The one canonical PDB input is [`../evidence/1hrc.pdb`](../evidence/1hrc.pdb), beside this replay folder; the launcher below passes those exact bytes to the frozen runner. The protocol was frozen as `hopID-37-E8-1.1`; fresh runs generate a new ephemeral AES-256-GCM key, a separate HMAC key and distinct random nonces. The seeded random payload remains seed `37037`. Keys are never written by the runner.

## Inputs

- `experiments/hopID/ticket-37/frozen-protocol.json` — frozen scope and frame/arm definitions.
- `../evidence/1hrc.pdb` — the sole versioned 111,213-byte host, SHA-256 `7d2156aa30fa67f181f5bd283ed49c1a69941fa231c04a23e7f1c9bb7078fc0c`.
- `experiments/hopID/ticket-36/short-id-config.json` — model parameters and sample grid.
- `src/markgray/hopID/{hopping,structure,ticket37,watermark}.py` — required runtime modules.
- `evidence/` in the parent ticket folder — frozen output and a copied, hash-matched input set.

## Fresh-key replay

From this directory run:

```sh
MPLCONFIGDIR=/tmp/hopid-mpl MPLBACKEND=Agg uv run --frozen --group dev python run_e8_replay.py
```

The runner writes a fresh result under `reports/hopID/ticket-37/` relative to this directory. Compare result fields and realized byte costs with `../evidence/e8-results.json`; random ciphertext, nonces, HMAC tags and exact JSON byte totals are expected to differ. The historical key material was ephemeral and is not recoverable from the saved record.

## Attempt in this ticket

The original ticket attempt used the archived project lock and CPython 3.12.16. `uv` stopped before launching Python because its cache did not contain the locked `scipy==1.18.1` macOS arm64 wheel and network connectivity was disabled. T76 later ran the fresh-key replay from an extracted release using the cached locked Python 3.12 environment; see [`ticket-76/replay-results.md`](../../ticket-76/replay-results.md). The initial dependency-resolution failure and later successful replay are separate outcomes.

The historical result records the original input path inside its execution snapshot. The replay launcher now resolves the same checksum-pinned bytes from the single canonical evidence copy without changing the frozen runner source or its historical provenance hash.

## Other checks

From `reports/hopID/ticket-61/`:

```sh
python3.12 -m unittest discover -s tests -v
python3.12 reconcile.py
python3.12 build_figure.py
swift replay/render_svg_macos.swift figure/hopid-nature-toc-seven-panel.svg figure/hopid-nature-toc-seven-panel.png
```
