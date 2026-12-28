# T191 — Uncertainty, controls, and available denominators

## Evidence audit

| Evidence block | Denominator | Audit result |
|---|---:|---|
| T175 matched structural pair | 1 structure pair, 1 shared literature rate | Unchanged/rigid-transform and missing-site controls pass; no pair-specific rate ratio, relaxation estimate, or pathway effect is available |
| T183 carrier comparison | 5 synthetic arms on one host and one task | Exact message and host-authentication outcomes tie; timing and byte counts are engineering measurements for that task, not chemical inference |
| T185 AI/reference structure set | 8 comparisons, 4 unique predictions, 3 lineages | Protein-coordinate metrics available; repeated references are nested within predictions; no prediction ensemble or kinetic outcomes |
| T187 source/reference binding | 8 authenticated records | All valid records decode; altered source and reference files reject |
| T189 watermark comparison | 0 qualifying matched marked/unmarked pairs | Documented skip accepted; watermark-effect claims excluded |
| T190 independent ET holdout | 0 eligible held-out groups | No group-level kinetic validation or uncertainty interval is estimable |

## Structural sensitivity, with limits

Across the five nested azurin reference comparisons, the one P00282 model has Cα RMSD 0.405–0.464 Å, local RMSD 0.607–0.778 Å, and contact Jaccard 0.908–0.947. These are observed ranges across five experimental references, not confidence intervals and not five independent model predictions. The single 1JZF/1JZG pair changes Cu–Ru distance by 0.0394 Å while sharing one kinetic record; it cannot establish a rate effect.

No bootstrap or inferential interval was calculated. The frozen protocol requires resampling independent systems, and no independent ET holdout group qualifies. Parameter uncertainty, cross-system prediction error, and a meaningful-effect comparison are therefore unavailable. This explicit null assessment closes the supported part of the audit while preserving the blocked T174/T176–T179/T190 conclusions.

## Controls

- T175 unchanged coordinates yield zero RMSD; a rigid transform is removed; absent sites remain `None`; a two-order rate change returns the hand-checked absolute log10 deviation of 2.
- T180–T183 use identical host/message/authentication inputs across matched carrier arms and report synthetic rates as assumptions.
- T187 rejects source or reference bytes changed by one byte.
- T189 is a documented no-pair skip. No artificial perturbation or unmarked prediction is substituted for a watermark pair.

## Audit conclusion

Available software controls and source-file checks pass. Scientific comparisons that require matched physical ET controls, independent systems, genuine watermark pairs, or replicated prediction ensembles remain unavailable. The controls support data-integrity and scope claims only.
