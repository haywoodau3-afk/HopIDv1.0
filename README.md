# HopID: electron-hopping message encoding for protein watermarking

Computational research data and reproducibility materials accompanying the ChemComm Communication. Prepared for release **v1.0** alongside manuscript v6.4. This is a release candidate until approved and deposited by the authors.

## What this release contains

| Folder | Scientific contents |
|---|---|
| `hopid_external/` | HopID external-record demonstration; recorded E8 encryption/decryption evidence, exact source 1HRC coordinates, frozen protocol, fresh-key replay code, reader/transport ledgers and independent ledger checks. |
| `hopids/` | HopID-S coordinate encoding and recovery implementation, original and marked PDB/mmCIF files, development and provisional panels, controls, failed writes, matched benchmark trials, configuration, source tests and provenance. |
| `archives/` | Original, unchanged HopID-S evidence archive used by the archive validator. It intentionally overlaps with the extracted `hopids/` directory. |
| `chemical_benchmarks/` | Chemical benchmarks, literature kinetics register, experimental and predicted protein coordinate inputs, cofactor geometry, comparison controls, and source/replay code. |
| `supporting_data/data/` | Manuscript-level CSV/JSON source tables, reported numerical outcomes, derivation and interpretation notes. |
| `supporting_data/review/` | Independent table verification script and prior verification summaries. |
| `artwork_source/`, `figures/`, `supporting_data/figures/` | Published-panel PNGs, current coordinate-derived artwork inputs, molecular render source, and scripts for main Figs. 1–3 and Supplementary Figs. S1–S3. |
| `MANIFEST_SHA256.csv` | Release candidate filenames, sizes and SHA-256 digests (excluding the manifest itself). |

The ticket numbers are stable historical identifiers for the archived scientific records and paths, not new experiments. Some historical notes refer to earlier development artifacts outside the curated release; the commands below are the supported release entry points.

## Install and replay

Use Python 3.12 in a clean environment. No GPU, new AlphaFold predictions, DFT, or MD is required for the checks below. The flat dependency list records versions used for this preparation; archived per-project lockfiles are retained as provenance. Work in a disposable copy of this checkout because several historical replay and figure scripts write results to their original relative paths.

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

Run the following from the repository root; each subshell uses the path expected by the corresponding archived code.

```bash
# Check the historical external-record evidence and recompute ledger summaries
(cd hopid_external && python reports/hopID/ticket-163/independent_replay.py)

# Validate the unmodified structural archive and recompute aggregate results
(cd hopids && PYTHONPATH=src python -m markgray.hopID.structural_package replay ../archives/hopID-S-evidence.zip)

# Recheck every archived control row and benchmark contrast used in the SI
python supporting_data/review/verify_hopid_s_tables.py

# Replay the chemical benchmark and AI/reference structure analysis
(cd chemical_benchmarks && PYTHONPATH=src python reports/hopID/ticket-192/replay_evidence.py)
```

For a **new E8 encryption run with disposable ephemeral keys**, from the repository root:

```bash
(cd hopid_external/reports/hopID/ticket-61/replay && MPLBACKEND=Agg python run_e8_replay.py)
```

The historical E8 keys and complete raw sidecar streams were not retained. The archived result and ledger checks are reproducible; a fresh encryption generates distinct ciphertext/nonces/tags. It does not recreate the original encrypted stream byte-for-byte. The HopID-S test configuration contains deliberately public reproducibility keys which are unsuitable for real deployment.

## Figure regeneration

From the repository root (on a copy):

```bash
python artwork_source/Fig1B_option1/make_figure1.py
python artwork_source/Fig2B_option2/make_figure2.py
python supporting_data/figures/make_retained_figures.py
python supporting_data/figures/make_v6_azurin.py
```

The first two scripts use the supplied rendered molecular artwork and coordinate-derived geometry. For full 3D rerendering, the `prepare.py`/`geometry.py` and `render.py` scripts can be run with Blender as described in the artwork source and submission notes; Blender is not required for the four figure commands above. The pre-rendered final panels are retained to document the publication artwork. Figure regeneration may produce differences in font rendering/anti-aliasing across environments. The original published-panel files are not overwritten in the frozen release candidate.

## Evidence boundaries

- HopID external-record encoding binds a theoretical response and digital record to unchanged protein coordinates. The unchanged coordinate file alone does not carry the external message.
- HopID-S uses a key-selected, coordinate-dependent model and small geometry changes to permit coordinate-only readout under the tested protocol. It is not a demonstrated universally robust, secret or experimentally physical watermark. Failed writes and wrong-key/perturbation outcomes are retained.
- No physical electron transfer or functional preservation has been measured. Application to generative models is a future direction, not an implementation of SynthIDBio.
- Source structure identifiers, source hashes, selection criteria and literature kinetic references are in the original datasets and manuscript/ESI. Retain source attribution and comply with the terms attached to third-party data.
- See `VERIFICATION.md` for the checks actually run on the prepared candidate.

## Citation and licensing

Please cite the accompanying paper and this versioned release. The authors must finalize the citation metadata, licence and third-party redistribution permissions before public release; see `LICENSE_PENDING.md`. The paper DOI can be added when issued. This candidate does not assert a licence for third-party data.
