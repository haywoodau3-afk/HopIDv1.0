# T185 — Predicted-structure assessment

[`assess_ai_pairs.py`](assess_ai_pairs.py) reads the T184 manifest and compares matched protein heavy atoms after Cα-based least-squares alignment. The pair-level measurements are in [`ai-pair-metrics.csv`](ai-pair-metrics.csv).

## Results

| Protein lineage | Pairs | Matched Cα | Cα RMSD range | All-atom RMSD range | Local RMSD range | Contact Jaccard range |
|---|---:|---:|---:|---:|---:|---:|
| Azurin, P00282 | 5 | 128/128 per pair | 0.406–0.464 Å | 0.807–0.932 Å | 0.607–0.778 Å | 0.908–0.947 |
| DNA photolyase, P00914 | 1 | 469/471 | 0.454 Å | 1.049 Å | 0.816 Å | 0.921 |
| Tuna cytochrome c, P81459 | 1 | 103/103 | 0.315 Å | 0.881 Å | 0.656 Å | 0.906 |
| Horse cytochrome c, P00004 | 1 | 104/104 | 0.350 Å | 1.194 Å | 0.725 Å | 0.900 |

All-atom RMSD uses common protein heavy atoms after alignment. The 8 Å local RMSD uses protein heavy atoms within 8 Å of any non-water reference cofactor/label atom. Contact Jaccard uses an 8 Å Cα cutoff and excludes separations of three or fewer positions in the matched Cα array. The two unresolved 1DNP residues are excluded from the common-atom comparison.

## What the measurements support

For these four sequences, the v6 protein models remain close to the selected experimental protein coordinates under the reported RMSD and contact measures. The five azurin rows and two cytochrome c rows reuse one prediction per accession, so the ranges describe reference-structure sensitivity rather than independent prediction variance. Only one prediction version was evaluated per accession; no ensemble interval is available.

All eight experimental structures include cofactors or attached labels that the AlphaFold models omit. The file comparison therefore cannot measure modeled Cu–Ru/Re/Os/heme/FAD/MHF positions, coordination geometry, donor–acceptor distance, or ET behavior. These are protein-only structural comparisons, and no cofactor atoms were transferred into the prediction files.

The 8 Å local shell and contact cutoff are descriptive settings. They were selected after the frozen validation protocol and are not confirmatory endpoints. `contact_jaccard` also uses matched-array separation, so its value for 1DNP is descriptive in the presence of two unresolved residues.
