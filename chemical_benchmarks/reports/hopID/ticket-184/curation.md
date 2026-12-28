# T184 — Prediction and reference curation

## Curated set

The local manifest contains **eight prediction/reference comparisons**, covering **four distinct AlphaFold DB predictions** and **three protein lineages**: azurin, DNA photolyase, and cytochrome c. Five comparisons reuse the same P00282 azurin prediction against five experimental structures; those observations are nested and are not five independent predictions. The set has fewer than five distinct prediction files because only four exact-sequence predictions with relevant local experimental structures were available without running a new folding model.

All four predictions are current AlphaFold DB model version 6 CIF files retrieved from the official prediction API on 2026-12-23. Their IDs, version, model date, source URL, file checksum, experimental reference ID, reference URL, local file checksum, chain, sequence-number mapping, and cofactor status are in [`pair-manifest.csv`](pair-manifest.csv). The original API metadata and model CIFs are stored in [`predictions/`](predictions/).

| Prediction | Species and accession | Experimental references | Sequence match | Reference cofactors |
|---|---|---|---|---|
| AF-P00282-F1 v6 | *Pseudomonas aeruginosa*, P00282 | 1JZF, 1JZG, 1JZH, 1JZI, 1JZJ | Reference labels 1–128 map to UniProt 21–148 and AF labels 21–148 | Cu and metal-label complexes; absent from model |
| AF-P00914-F1 v6 | *Escherichia coli*, P00914 | 1DNP | Reference labels 1–471 map to UniProt 2–472 and AF labels 2–472; 469 residues are observed | FAD and MHF; absent from model |
| AF-P81459-F1 v6 | *Thunnus alalunga*, P81459 | 3CYT | Reference labels 2–104 map to UniProt and AF labels 1–103 | Heme c; absent from model |
| AF-P00004-F1 v6 | *Equus caballus*, P00004 | 1HRC | Reference labels 2–105 map to UniProt and AF labels 1–104 | Heme c; absent from model |

## Eligibility and limits

All pairs have an exact UniProt accession match and a documented chain-level sequence-number transform. The azurin experiments include attached Cu and artificial Ru/Re/Os labels; the AlphaFold model contains only the protein. The photolyase reference contains FAD and MHF, and both cytochrome c references contain heme c. Those cofactors are **reference-transferred coordinates only**. No cofactor position or coordination geometry is predicted by these AlphaFold files.

The first three lineages provide structural comparisons. They do not provide equivalent ET training and holdout sets. The five azurin references share one predicted model, and the two cytochrome c references are different species. These pairs can describe protein-coordinate agreement and missing chemistry; they cannot estimate independent AI chemical-fidelity performance or rate prediction accuracy.

## Provenance sources

- AlphaFold DB model API: `https://alphafold.ebi.ac.uk/api/prediction/{UniProt accession}`.
- Experimental coordinate files: the RCSB PDB CIF download URLs recorded per row in the manifest.
- Local files include SHA-256 digests so the exact analysis inputs can be checked offline.
