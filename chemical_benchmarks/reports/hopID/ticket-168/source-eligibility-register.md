# T168 · Screen for matched ET structures and kinetics

**Screen date:** 2026-12-23 UTC  
**Status:** candidate screen complete; no independent holdout is locked.

## Screening rules

A record is eligible for a structure–kinetics comparison only if the structural model can be tied to the experimental construct and relevant redox pair, and the rate definition, redox states, conditions, distance convention, and source are identifiable. A PDB entry for the same protein family alone is not a matched structural record. Values in an abstract are discovery evidence and need verification against the article's tables and methods before extraction.

## Candidate register

| Candidate system | Structure and source | Kinetic evidence | Screen outcome | Group/holdout status |
|---|---|---|---|---|
| Ru-labelled *Pseudomonas aeruginosa* azurin, His83 series | PDB 1JZF, 1.50 Å X-ray structure. RCSB lists 1JZE–1JZJ as structures associated with the primary citation. [RCSB 1JZF](https://www.rcsb.org/structure/1JZF) | Crane et al. report measured single-crystal Cu(I)-to-metal-label rates for His83-modified azurins and related oxidants. The exact ligand/state, temperature and uncertainty must be mapped entry-by-entry from the paper. [DOI 10.1021/ja0115870](https://doi.org/10.1021/ja0115870) | **Strong candidate**, not yet extracted or admitted as a final row. Verify coordinate entry, construct, copper state, label atoms and same-condition rates. | One bacterial azurin lineage and one study group. Treat the full series as one group unless independent provenance is demonstrated. No holdout assigned.
| Re-labelled azurin with tryptophan hopping | PDB 6MJS, 6MJT and 6MJR contain related Re/Trp azurin constructs; confirm each atom/variant mapping against the primary paper. [wwPDB 6MJT](https://www.wwpdb.org/pdb?id=pdb_00006mjt) | Takematsu et al. report kinetic and yield evidence for tryptophan-mediated electron flow. [DOI 10.1021/acscentsci.8b00882](https://doi.org/10.1021/acscentsci.8b00882) | **Conditional candidate.** The interfacial/dimer pathway and species of each rate require careful matching. Do not collapse intra- and intermolecular routes into one donor–acceptor distance. | Same *P. aeruginosa* azurin lineage as the 1JZF series. Not an independent-lineage holdout.
| Zn/Fe tuna cytochrome c crystals | PDB 3CYT provides refined tuna cytochrome c coordinates, and the 2001 paper reports structures of Zn/Fe cocrystals refined using a 3CYT model. [RCSB 3CYT](https://www.rcsb.org/structure/3CYT) | Tezcan et al. report measured rates of 320 s⁻¹ for Zn-cyt c → Fe(III)-cyt c and 2000 s⁻¹ for Fe(II)-cyt c → Zn-cyt c⁺ at a stated 24.1 Å Zn–Fe distance. [PMC article](https://pmc.ncbi.nlm.nih.gov/articles/PMC33153/) | **Conditional candidate.** The exact cocrystal coordinates, construct occupancy, assembly and atom-level donor/acceptor correspondence must be verified. The single 3CYT entry cannot be presumed to be the full mixed-metal experiment. | Separate cytochrome-c system, potentially an independent group after exact structure and experiment matching. Candidate holdout only after verification.
| Native azurin long-range intraprotein ET | Published kinetic measurements exist for *P. aeruginosa* and *Alcaligenes* azurins. [PMC article](https://pmc.ncbi.nlm.nih.gov/articles/PMC297973/) | The article reports distinct fast bimolecular and slower intramolecular phases under specific conditions. | **Conditional candidate.** Separate rates by phase and species; the bimolecular phase is not a donor–acceptor pair in one monomer. The source's associated structure/accessions and precise assignments remain to be verified. | Potential second azurin species, but same broad copper-protein class. No holdout yet.
| Bacterial photosynthetic reaction center | Structurally characterized multi-cofactor complexes have extensive measured ET literature. [PDB 1PRC entry](https://www.rcsb.org/structure/1PRC) | Multiple kinetic transitions are known, but a rate-to-specific-structure, cofactor-state and condition match was not established in this screening pass. | **Lead only.** Must resolve state/transition mapping and cofactor distance definitions before eligibility. | Potential independent system; no holdout yet.

## Current decision

Only the His83-labelled azurin series is a strong immediate candidate from this screen. The evidence does not yet demonstrate the target of 3–5 matched systems, three independent groups, or one to two independent test groups. T169 and T170 must verify the structures and kinetics separately, and T171 must match redox sites to specific reactions. If a minimum of two independent systems remains unavailable, T174 should be reported as a bounded case study rather than a broad validated benchmark. T190 cannot claim independent validation until at least one untouched, eligible group is identified.

## Limitations

This was a focused source screen, not a systematic review or complete extraction. It relied on publisher, PubMed/PMC, and PDB records. The apparent candidate numbers do not establish that there are enough independent systems. No structure–kinetics result was computed during this screen.
