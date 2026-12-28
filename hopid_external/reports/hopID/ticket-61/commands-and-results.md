# Commands and results · ticket 61

## TDD and reconciliation

The new `reconcile_e8` seam was tested behaviorally. Tests check all 18 case/control totals, complete meaningful AES-GCM byte costs, companion removal, and rejection of mutated totals or host bytes.

```sh
python3.12 -m unittest discover -s reports/hopID/ticket-61/tests -v
```

Result: **6 tests passed**. The tests use only the Python standard library.

```sh
cd reports/hopID/ticket-61
python3.12 reconcile.py
```

Result: 18 cases, 18 exact clean recoveries, 12/12 tamper rejections, 12/12 uncorrected first-record erasure failures, 6/6 Hamming erasure recoveries, 1,000 injected Hamming erasures, and 1,385,718 companion-wire bytes for the meaningful AES-GCM/no-compression case.

## Fresh-key replay attempt

From `reports/hopID/ticket-61/replay/`:

```sh
MPLCONFIGDIR=/tmp/hopid-mpl MPLBACKEND=Agg PYTHONPATH=src uv run --frozen --group dev python experiments/hopID/ticket-37/run_e8.py
```

Result: CPython 3.12.16 was selected, then `uv` failed to download the locked `scipy==1.18.1` macOS arm64 wheel because network connectivity is disabled and the wheel was not cached. Python did not launch the runner. No new E8 result, AES key, HMAC key or nonce was generated. The archived E8 JSON remains the historical result.

## Figure

```sh
python3.12 reports/hopID/ticket-61/build_figure.py
swift reports/hopID/ticket-61/replay/render_svg_macos.swift reports/hopID/ticket-61/figure/hopid-nature-toc-seven-panel.svg reports/hopID/ticket-61/figure/hopid-nature-toc-seven-panel.png
```

Result: SVG built from the archived PDB and frozen E8 JSON; Swift rendered a 4600×3020 PNG. The figure labels external sidecar pairing and separates companion-wire from host-PDB bytes.

## Source-byte check

The archived source PDB and frozen protocol both report 111,213 bytes and SHA-256 `7d2156aa30fa67f181f5bd283ed49c1a69941fa231c04a23e7f1c9bb7078fc0c`. After the failed replay attempt, both copies returned that digest and `cmp` exited 0. See [`file-preservation.md`](file-preservation.md).
