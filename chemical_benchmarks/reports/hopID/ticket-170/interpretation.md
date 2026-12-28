# T170 — Literature kinetics and eligibility

## What the table contains

[`kinetics.csv`](kinetics.csv) contains 12 source-linked observations. Six entries come from the His83 azurin single-crystal series, two from Zn:Fe tuna cytochrome c crystals, and four reported time constants from the Re126WW azurin solution photocycle. The records preserve author-reported uncertainty where available. Reciprocal time constants are marked as derived and are not represented as elementary rate constants unless the source assigns them that way.

The 2001 azurin paper reports rates for Cu(I) reacting with Ru(III), Os(III), or a photooxidized Re label at a center-to-center separation of approximately 17 Å. It reports a reorganization energy range of 0.6–0.8 eV for the Ru(bpy)2(im) reaction. The 1JZF and 1JZG structures are an oxidized/reduced coordinate pair for one Ru(tpy)(phen) construct. They do not form separate kinetic observations. Values for individual ΔG° and λ outside the paper’s stated range were not recovered and remain blank.

The 2001 tuna cytochrome c study reports an interprotein Zn–Fe separation of 24.1 Å. Its 320 s⁻¹ charge-separation value is calculated by subtracting the approximately 80 s⁻¹ intrinsic decay from a 400 ± 100 s⁻¹ fast phase. The article reports 2,000 ± 500 s⁻¹ for charge recombination. The structural model was refined from 3CYT, not from an atomic model of the mixed-metal cocrystal itself. These are one study group and cannot be split into train and holdout groups.

The 2019 Re126WW azurin paper reports a multistep solution photocycle. It includes W124-to-excited-Re transfer over 400–475 ps, W122-to-W124 radical transfer over 7–9 ns, Cu(I) oxidation with a 68 ± 5 ns observed rise, and an approximately 120 μs ground-state recovery. The reciprocal values in the CSV are unit conversions. The 68 ns feature is an observed transient in a sequential photocycle and does not identify a standalone one-step rate. It must not be compared with elementary crystal ET rates as if the endpoints were the same.

## Mechanism and parameter caveats

Later work directly challenges an elementary ET interpretation for some Ru(bpy)2(im)-azurin photoinduced phases. Tobin and Wilson report that energy transfer and Zn-metalated azurin contamination can explain phases previously assigned to electron transfer. This makes the historical RuHis83 measurements important, but not a clean plug-in training set without re-auditing the original raw traces and phase assignments. [Tobin and Wilson, JACS 2014](https://doi.org/10.1021/ja412308r).

More recent work on Ru-modified azurin finds pH-dependent ET/PCET behavior and reports that rate constants do not follow a fixed-parameter semiclassical model across pH. pH, protonation, redox-state preparation, and photochemical mechanism therefore belong in any valid model record. They are not available uniformly in the table. [Ghazi and Warren, Molecules 2025](https://doi.org/10.3390/molecules30030472).

## Frozen interpretation

These data support a curation and mechanistic-audit paper workflow. They do not support a train/test benchmark with three independent groups, a general rate predictor, or a claim that structural descriptors add chemical value beyond geometry. All azurin records belong to a related experimental lineage. The tuna system adds one independent lineage but its exact cocrystal coordinates are not present. The AI structure and watermark comparisons cannot be tested against this small kinetic table.
