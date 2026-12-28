# T153 · Communication scope and evidence separation

**Review status:** complete · evidence-bounded proposal, not author publication approval

## Proposed question

Can a declared digital sidecar protocol recover short messages over unchanged public protein structure files, and what kinetic information is lost when a two-state response is observed only on its own relaxation-time scale?

The strongest possible ChemComm contribution from this ticket cycle is a compact computational demonstration of message transport plus a clear limit on inference from a normalized response. The response is an assumed two-state model. It is not measured electron transfer, a redox-state assignment, or structural watermark recovery.

## Result and panel allocation

| Result | ChemComm POC | Flagship | Evidence and boundary |
|---|---|---|---|
| R1 · detached companion recovery and byte accounting | Primary only if the fresh T162 message × host matrix passes | May cite the method, but should not reuse the same attempt rows as an independent benchmark | T61 and T108 are historical one-host replays; T68 is selected external-carrier development evidence. |
| R2 · two-state observation map | Primary theory panel | May reuse the equation as background, with citation to the POC | A model result, conditional on the symmetric two-state assumptions. |
| R3 · clock, sampling and disturbance effects | Primary computational panels if T159–161 pass | Separate flagship tests must address structural exchange and population evaluation | Fresh values in this cycle are hypothetical model outputs, not protein kinetics. |
| R4 · coordinate-only recovery | Omit | Flagship question only | No positive protein coordinate-only result is established here. |
| R5 · matched controls and costs | POC controls and table | Flagship requires its own matched endpoint and budget | Response-reader classification and encrypted transport are separate tasks. |
| R6 · independent family generalization | Omit | Flagship benchmark | Five previously exposed development structures are not a holdout. |
| R7 · live generation provenance | Omit | Flagship or a later provenance study | No live service or issuer is part of this cycle. |
| R8 · traceability and replay | Methods / SI | Reproducibility infrastructure | Hashes and commands are reported; independent-group generalization is not implied. |

**Candidate panels:** Figure 1, the observation equation and absolute versus scaled clocks; Figure 2, full trace versus one sample plus precision/noise controls; Table 1, encrypted transport and size accounting across five messages and five development hosts. Any figure based only on T61, T68, or T108 must be marked historical and must not be combined with new attempts in a shared denominator.

## Separation and prior decisions

This proposal is not the previously rejected standalone temporal-only Paper I in T85. The new candidate adds an authenticated external-companion transport demonstration and four prespecified computational investigations. T85's decision and T99's combined-flagship deferral remain historical and unchanged until the author reviews the new evidence. The POC may own the new T153–164 figures and attempt rows. A later flagship must use distinct primary data for any new performance claim and disclose overlap in methods and equations.

The five new hosts are drawn from the T68/T63 development panel. They increase message/host coverage for this software demonstration, but add **zero independent host families** and do not establish population performance. The Cα pairs are deterministic virtual anchors. Their successful use only establishes that this software path accepts these five files.

## Chemical decision and possible null result

Under a common physical clock, sampled occupancy can vary with the assumed rate. Under a clock scaled by that same rate, the symmetric model predicts identical normalized occupancy traces. The practical implication is that normalized occupancy alone cannot recover the rate scale; physical timestamps or another calibrated observable are required. If the encoded bit is only the initial state, both clock arms may decode it equally well. A finding of no bit-recovery advantage is therefore plausible and would not establish equivalence beyond the frozen synthetic conditions.

The central chemistry value remains uncertain. No measured cofactor locations, free energies, reorganization energies, or kinetic observations enter this cycle. T156 found no prior-work gap that converts the mathematical scaling identity into new protein chemistry by itself. The manuscript should advance to ChemComm only if the author judges the new digital transport result to be chemically significant and can make the connection without presenting virtual Cα anchors as redox centers.

## Verification and limits

Inputs: T85, T99, T131, T135, the 160Q audit, the current claim register, and tickets T153–164. Expected outcome: preserve earlier decisions, map each result, separate prior exposure, and identify a chemistry decision. Observed: the mapping above is complete; the paper's incremental chemical value remains a decision for author review. No prior review was rewritten. The frozen experimental protocol is T157. See `evidence-map.csv` and `verification.md`.
