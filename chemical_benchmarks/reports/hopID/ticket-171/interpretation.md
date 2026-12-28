# T171 — Redox-site and reaction mapping

## Mappings retained

The site table is in [`redox-mapping.csv`](redox-mapping.csv). Deposited center coordinates were parsed from mmCIF atom-site records. Metal labels and His coordination were checked against the PDB `struct_conn` records. For 1JZF, Ru at author residue 903 coordinates His83 NE2 at 2.024 Å, with copper at author residue 901. For 6MJS, Re at author residue 202 coordinates His126 NE2 at 2.276 Å, with copper at author residue 201. The PDB sequence mappings are given in each row.

For the six primary Crane et al. single-crystal records, the construct and donor/acceptor centers can be assigned. Static structures do not contain the reaction’s transient electronic state. This is particularly important for Ru(III) and the photooxidized Re acceptor. Distances therefore describe atom positions in the corresponding labeled construct and do not prove a single-step ET mechanism.

For Re126WW azurin, the chain-A Cu–Re center distance is 22.9691 Å. The study’s measured photocycle is in solution while the reference structure is a crystal. It supplies a supported site and intermediate map, but it is not a same-condition structure–rate pair. The 400–475 ps and 7–9 ns steps map to different sites from the 68 ns Cu oxidation transient. The approximately 120 μs recovery has no uniquely assignable atom pair.

## Rejections and holds

- The two tuna cytochrome c rate records are interprotein lattice reactions. The 3CYT single-protein model is the reference used to refine the mixed Zn:Fe cocrystal, not the exact cocrystal coordinate set. The reported 24.1 Å center separation is retained as a literature descriptor. No atom-level donor/acceptor structure pair is accepted.
- 1JZE is a published Ru(bpy)2(im)-His83 construct, but its local coordinate file was not included in this snapshot. Its geometry and state details remain on manual hold.
- The six legacy His-site azurin values from the 1999 review do not yet have matched primary measurements and coordinate files in this inventory. They are not eligible for site-level model fitting.
- The 2014 alternative energy-transfer interpretation and Zn contamination concern prevent treating the early Ru(bpy)2(im) observed phases as uncomplicated ET rates without source-trace reanalysis.

## Group split

The azurin constructs and their derivatives are held together as one development lineage. The tuna cytochrome c study is a second lineage, but its mixed-crystal geometry is not atom-mapped. No independent third group or held-out group qualifies. The frozen protocol therefore permits no fit or performance claim. These data are descriptive cases only.
