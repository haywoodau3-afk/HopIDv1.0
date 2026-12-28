# T186 — ET fidelity of the curated prediction pairs

## Eligibility result

The eight T184/T185 pairs support protein-coordinate comparisons only. Every AlphaFold DB v6 model is a protein-only structure, while each corresponding experimental reference contains chemistry that is absent from the model: Cu and artificial metal labels for azurin, FAD/MHF for photolyase, and heme c for cytochrome c.

| Evidence | Count | Status |
|---|---:|---|
| Protein-coordinate comparisons | 8 | Reported in T185 |
| Distinct prediction files | 4 | One per UniProt accession |
| Pairs with predicted cofactor positions | 0 | No cofactor coordinates in any model |
| Pairs with matched kinetic observations | 0 | No direct model-to-experiment kinetic pairing |
| Supported predicted ET rates, relaxation times, or path ranks | 0 | Unavailable, not zero |

No ligand geometry, metal–metal distance, coordination angle, Marcus parameter, site rate, relaxation time, or pathway rank is transferred from an experimental reference to an AlphaFold prediction. The T185 local RMSD is a protein-coordinate measurement near reference cofactor atoms; it does not represent predicted cofactor geometry. There is no numerical chemical-fidelity comparison for these pairs.

## Scope decision

This ticket records an explicit negative result: current pair data do not support a claim that AlphaFold prediction error causes an ET-rate or pathway error in these systems. The protein-only structural results can appear as a limitation or feasibility check. Any future ET comparison needs a method that predicts or explicitly transfers cofactor coordinates, a frozen transfer protocol, and matched independent kinetics.
