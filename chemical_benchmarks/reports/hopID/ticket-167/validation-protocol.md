# T167 · Frozen Paper I validation protocol

**Version:** 1.0  
**Freeze date:** 2026-12-23 UTC  
**Scope basis:** T165 and T166  
**Purpose:** set analysis choices before new benchmark outcomes are inspected.

## Hypotheses

- **H1, ET benchmark:** a chemically parameterized ET model predicts independent literature measurements better than a distance-only baseline on eligible matched observations.
- **H2, chemical fidelity:** ET-model response identifies consequential differences among matched structural variants beyond global RMSD and local structural geometry scores.
- **H3, carrier value:** a kinetic HopID representation provides a useful chemical-information or verification benefit over an authenticated static descriptor record at matched inputs and precision. A smaller or tied static record does not support a kinetic-carrier advantage.
- **H4, AI structures:** the evaluation can be applied to documented AI predictions against matched experimental references where residue mappings and redox sites are supported.
- **H5, watermark effect:** only genuine marked/unmarked coordinate pairs can test an effect of watermarking on ET descriptors. If such pairs are unavailable, this hypothesis is untested and watermark-effect language is excluded.

## Primary endpoints and comparators

1. **Kinetic prediction:** held-out-group absolute error and root mean square error in log10(rate), with Spearman rank correlation and pathway-order agreement as secondary measures. Compare distance-only, Marcus, and a multistate model only when inputs support each model.
2. **Chemical fidelity:** paired absolute change in log10 predicted rate, with site-distance and coordination changes. Compare against global and local RMSD, contact preservation, and natural structural variation.
3. **Carrier comparison:** exact message recovery, authenticated acceptance/rejection, chemical descriptor recovery error, coordinate change, bytes, and wall time. Use the same structure, message, parameter inputs, authentication policy, and declared numerical precision in all arms.
4. **AI application:** per-pair global/local structure and ET descriptor differences, with eligibility and cofactor source stated for each pair.

## Sampling, grouping, and leakage

- The independent unit for generalization is a distinct experimental system/group, not a perturbation, repeated observation, message, or structure copy.
- Reserve whole systems before fitting. Exclude any T63/T68/T162 previously exposed host from independent validation. The five historic files are development-only.
- Keep constructs, redox labels, linked variants, and replicate structures from one experimental system in one partition.
- Use leave-one-system-out analysis only when the number of eligible groups permits it. Report every held-out group separately.
- Record failed mappings and exclusions before calculating comparative metrics. Do not replace an excluded record after observing its prediction error.

## Uncertainty and interpretation

- Report literature measurement uncertainty, structural variation, and ET-parameter sensitivity separately.
- A chemical change is consequential only if its paired effect exceeds the uncertainty interval defined from measurement plus model-parameter uncertainty and occurs in at least two eligible independent systems. If fewer than two systems qualify, report a case study.
- A non-significant difference is not evidence of equivalence. A tie or ceiling result remains a tie or ceiling result.
- Bootstrap at the independent-system level. Do not treat repeated perturbations or messages as independent samples.
- Report log rates, units, rate definitions, and conversions. Do not pool bimolecular and unimolecular constants without a justified transformation.

## Structural controls

Include unchanged coordinates, rigid translation/rotation, matched global RMSD with distinct local-site changes, and natural experimental conformational alternatives where available. Screen generated structures for clashes, backbone/side-chain validity, and cofactor coordination before interpretation. Label synthetic perturbations as sensitivity controls rather than protein dynamics.

## Claim and stopping rules

- An ET-prediction claim requires valid donor/acceptor assignments and held-out comparison. Otherwise, report only descriptors or model calculations.
- An AI-structure claim requires source/version records and a compatible reference mapping.
- A watermark-effect claim requires genuine paired outputs. If not available, close T189 with a documented skip and omit the effect claim.
- T193 must state whether the chemistry result meets the ChemComm significance threshold. The author selected ChemComm as the target, but submission remains subject to that evidence review and final author approval.

## Reproducibility

Record source identifiers and versions, raw-to-processed mappings, exclusions, model parameters, software version, seeds, outputs, and generated figure data. Analysis code must be callable through public package functions or command-line/report interfaces. Test only those approved public seams.

## Deviations

Any change to endpoints, group split, inclusion rules, meaningful-effect interpretation, or claims after accessing new outcomes must be timestamped with reason and consequence. Report deviations alongside the results.
