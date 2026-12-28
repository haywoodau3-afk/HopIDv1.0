# T175 — Matched structure-pair metrics

## Replayed comparison

[`analyze_1jzf_1jzg.py`](analyze_1jzf_1jzg.py) aligns the 1JZG model onto 1JZF using 128 matched Cα atoms, chooses the highest-occupancy conformer per atom key, and calculates metrics with the public `compare_structure_pair` API. The resulting data are in [`pair-metrics.csv`](pair-metrics.csv).

| Metric | 1JZF vs 1JZG |
|---|---:|
| Matched polymer atoms | 974 |
| Cα RMSD | 0.0716 Å |
| All-atom RMSD | 0.2506 Å |
| Local all-atom RMSD within 8 Å of either metal | 0.0811 Å |
| Cα contact Jaccard, 8 Å cutoff and sequence separation >3 | 0.9756 |
| Cu–Ru center distance, 1JZF → 1JZG | 16.5967 → 16.6360 Å |
| Cu–Ru distance change | +0.0394 Å |
| Gly45 O–Cu–Cys112 S angle | 96.51° → 97.27° |

These are coordinate differences between oxidized and reduced structural models of one construct. The small distance change is not a measured rate change. Both structures map to one 3.0(15) × 10⁶ s⁻¹ literature record, so an absolute log-rate ratio between structures is unavailable. No directional forward/reverse relaxation parameters or competing path measurements exist for this structural pair. Those fields are recorded as unavailable, not zero.

## Controls and checks

`tests/test_hopID_structure_metrics.py` checks an unchanged pair, a rigidly transformed pair, missing-site handling, and a hand-verified two-order-of-magnitude rate deviation. The test also checks that partially supplied site pairs and nonpositive rates fail explicitly. `tests/test_hopID_hopping.py` separately checks population and path metrics.

## Deviation and scope

The frozen T167 protocol specified local structure and contact comparisons but did not freeze an atom radius or a contact cutoff. At 2026-12-23 06:15 UTC, this implementation records 8 Å for both as descriptive single-case settings, excludes Cα pairs separated by three or fewer matched residues, and treats Cα as the alignment set. The values are not confirmatory endpoints and are not used for model fitting. A confirmatory multi-system run would require a new frozen version before outcome inspection.

This pair is an unchanged construct with a redox-state change, not a physical perturbation benchmark. It provides a baseline for structural similarity and a report on local metal geometry. It does not show chemical value beyond geometry.
