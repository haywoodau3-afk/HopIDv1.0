# T169 — Experimental structure curation

## Scope and source snapshot

The local inventory contains 11 coordinate models downloaded from the RCSB PDB and represented as mmCIF. Each local file is identified by SHA-256 in [`structure-inventory.csv`](structure-inventory.csv). The source revision is the latest model revision recorded inside that file. The data cut is 2026-12-23. The principal source pages are [RCSB 1JZF](https://www.rcsb.org/structure/1JZF), [RCSB 1JZG](https://www.rcsb.org/structure/1JZG), [RCSB 1JZH](https://www.rcsb.org/structure/1JZH), [RCSB 1JZI](https://www.rcsb.org/structure/1JZI), [RCSB 1JZJ](https://www.rcsb.org/structure/1JZJ), [RCSB 2I7O](https://www.rcsb.org/structure/2I7O), [RCSB 6MJR](https://www.rcsb.org/structure/6MJR), [RCSB 6MJS](https://www.rcsb.org/structure/6MJS), [RCSB 6MJT](https://www.rcsb.org/structure/6MJT), [RCSB 3CYT](https://www.rcsb.org/structure/3CYT), and [RCSB 1DNP](https://www.rcsb.org/structure/1DNP).

The model identity checks use the deposited polymer sequence and `_struct_ref_seq` alignment records, not a guessed chain-name match. For the P. aeruginosa azurin series, the deposited sequence maps to UniProt P00282 with the stated residue offset. For 1JZI and 1JZJ, author chain B is numbered 201–328 while chain A is 1–128. For 6MJS, chains B–D have incomplete coordinate coverage even though chain A is complete. 1DNP has two unobserved polymer residues per chain. These differences are retained in the inventory rather than silently renumbered.

Redox-center distances are Euclidean distances between the deposited copper and Ru/Re/Os metal coordinates for author chain A. The values reproduce the paper’s approximately 17 Å His83 azurin distance and approximately 23 Å Re126WW distance within the resolution and model definition. They are coordinate descriptors, not path lengths or kinetic predictions. The center-to-center convention is not interchangeable with edge-to-edge, closest-atom, or donor-to-acceptor distance conventions.

The alternate-conformation column counts distinct nonblank alternate residue labels in the atom-site records. It is an inventory flag, not a refinement-quality score. Nonpolymer component codes are taken from deposited atom records. They include redox metals and covalently linked sensitizers. No waters are listed.

## Eligibility

- 1JZF and 1JZG are the oxidized and reduced structures of the same Ru(tpy)(phen)-His83 azurin construct. They are one construct pair, not independent samples.
- 1JZH, 1JZI, and 1JZJ are related His83 azurin constructs with different labels. They support construct-level geometry comparisons but share the same protein lineage and research group.
- 2I7O is a distinct engineered azurin construct and is not treated as an independent validation group.
- 6MJR, 6MJS, and 6MJT are Re126 azurin constructs. The structures include Cu and Re components and map to P00282 with engineered residues. Their published kinetic measurements are in solution, so they do not establish a same-condition crystal geometry–rate pair.
- 3CYT is a tuna cytochrome c structure used as the reference model for Zn:Fe cocrystal refinement in the kinetic study. It is not the exact mixed-metal cocrystal structure, and its coordinates must not be described as such.
- 1DNP is retained as a structurally documented alternative lineage with resolved FAD and MHF cofactors. No eligible kinetics record is linked here.

The downloaded 1JM0 four-helix bundle and 1JZK hemoglobin files were inspected and excluded because they are not target ET constructs. RCSB PDB files and article data remain subject to their source terms and attribution. The local inventory is sufficient for construct tracing but does not establish three independent kinetic groups or a holdout set.

## Redox-site atom check

For 1JZF, atom-site entries identify Cu at author residue 901 and Ru at sensitizer residue 903 in chain A. The directly calculated center distance is 16.5967 Å. In 1JZG the Cu(I) site and Ru center are at 16.6360 Å. The 6MJS chain-A Cu/Re centers are 22.9691 Å apart. Ligand identity and engineered histidine attachment are recorded by the PDB construct descriptions and coordinate components. These checks establish positions in the deposited models only. Reaction-state assignment and kinetic matching are handled separately in T170–T171.

## Limitations

This is a curated reference set, not an experimentally balanced benchmark. The 1JZF/1JZG redox pair and Re126 variants all come from related azurin work. The cocrystal study reports an interprotein distance of 24.1 Å and refines its mixed crystal model against 3CYT, which prevents assigning that interprotein reaction to one chain’s isolated metal distance. The structural count therefore exceeds the number of independent, chemically mapped kinetic groups.
