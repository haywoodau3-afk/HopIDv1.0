# HopID-S | Computational analysis

## Outcome

The frozen multihop protocol recovered H and A from separate 1HRC copies using
coordinate-only reads. The same two patterns were writable in three of five
development structures and two of four provisional validation structures.
This establishes a finite digital demonstration. It does not establish capacity
for all 256 bytes, physical electron-transfer rates, biological function or
cryptographic authentication.

The original keyed ordering failed the 1HRC byte demonstration. An exploratory
second policy ranks sites by fixed Cα crowding and excludes sites within 8 Å
of nonwater heteroatoms. It uses the key to break ties. The key therefore has
limited influence on the selected sites. The development-only sweep selected
β = 1.1 Å⁻¹ and step 0.04 by its distortion tie-break. All settings tied at zero
mean exact recovery at the primary 0.03 Å noise level. See
[the complete sweep](benchmark-final.json) and [the freeze](protocol-freeze.json).

## Clean byte trials

Each entry counts the two prespecified byte patterns written and read exactly.
The denominator includes failed writes. The distance and single-hop methods
share the same mapped quantizer and agreed in these trials.

| Group | Distance | Multihop |
|---|---:|---:|
| Development 1HRC | 1/2 | 2/2 |
| Development 1JZF | 0/2 | 2/2 |
| Development 1UBQ | 2/2 | 0/2 |
| Development 4ZAU | 0/2 | 2/2 |
| Development AF-P00914-F1 | 2/2 | 0/2 |
| Provisional 1YES | 0/2 | 0/2 |
| Provisional 1FBH | 0/2 | 0/2 |
| Provisional 2ST1 | 0/2 | 2/2 |
| Provisional 1QDV | 2/2 | 2/2 |

The study also attempted one-bit and four-bit patterns. Individual slot
reachability and joint failures are recorded in the study ledgers. Maximum
all-atom RMSD across successful writes was 0.0280 Å in development and
0.0158 Å in the provisional panel. Maximum local shifts were 0.637 Å and
0.666 Å respectively. The geometric screen reported no new severe clashes.
Backbone and cofactor coordinates were fixed by construction. The heavy-atom
clash and staggered χ1 checks are heuristic. They do not verify function.

## Exchange, noise and keys

Among written bytes, PDB three-decimal, mmCIF three-decimal, conversion and
composed exchange recovered 6/6 development multihop copies and 4/4 provisional
multihop copies. Distance recovered 5/5 and 2/2. These are conditional counts.
At 0.03 Å per-axis Gaussian noise, multihop recovered 0/18 and 0/12 repeated
byte trials respectively. Distance recovered 1/15 and 0/6. Repeated seeds and
messages share proteins and do not provide independent protein replicates.

Wrong-key multihop reads matched 65/192 development and 21/128 provisional
marked byte targets. Unmarked wrong-key matches were 0/320 and 0/256.
The repeated key draws are conditional on the same structures. These results
show weak key discrimination. The 1HRC alternate byte matched 32/32 wrong
keys. The eight-bit demonstration offers no authentication guarantee.

The matched multihop-versus-distance contrast had zero common-support byte
pairs at the frozen distortion tolerances for the primary noise setting.
The evidence does not establish a multihop advantage at matched distortion.
The full sweeps retain failed writes, edge-summary comparisons and noise
trials. Repacking used a greedy χ1 clash-only proxy with fixed backbone and
protected regions. It is a limited sensitivity challenge and cannot establish
robustness to routine force-field repacking.

## Validation and deviations

The reservation used a deterministic RCSB search snapshot and a local
observed-chain inventory. The selection screen used alignment version 1.
External exposure history was never independently audited. The later version
2 screen flagged all four groups, including matches to a four-residue
historical chain. The frozen release also compared a deduplicated inventory
digest to the committed full-list digest. The [post-release audit](validation/post-release-audit.json)
confirms that the full inventory digest matches. Longer-chain sensitivity still
contains screening matches. We retain the original exploratory classification.
No group was replaced and no scoring parameter was changed.

The first release attempt stopped on a relative output path before scoring.
The same frozen code was rerun with an absolute output path. The error exposed
one accession after the freeze. No results were inspected before the retry.
The Python reader uses a restricted subprocess with an audit hook and anonymous
coordinate files. The host denied sandbox-exec, so this is not an operating-system
security boundary against hostile code.

The study uses virtual CA and side-chain sites with assumed distance-decay
parameters. The two isolated irreversible route times do not represent a
full competing-network first-passage time. No independent experimental ET
measurements were validated. The predicted photolyase has no cofactors in
the supplied coordinate model.

## Evidence and replay

- [Panel and protection catalogue](panel-inventory.json) and [torsion ledger](torsion-trials.jsonl)
- [Final development trials](development-final/development.json) and [restricted controls](development-v2/controls-challenges.json)
- [Validation release](validation/release.json), [trials](validation/study/development.json), [controls](validation/controls.json) and [benchmark](validation/benchmark.json)
- [Repacking proxy results](benchmark-repacking.json) and [earlier exploratory benchmarks](benchmark-fine-grid.json)

The local archive contains the code, dependency lock, inputs and numerical
ledgers. Replay verifies file hashes, recomputes trial aggregates and rereads
the saved marked coordinates. It does not rerun the entire noise experiment.
No figures, manuscript text or submission actions are included.
