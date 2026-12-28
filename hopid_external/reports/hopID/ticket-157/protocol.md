# T157 · Frozen computational protocol v1

**Status:** frozen before T158 qualification and before T159–162 outcome generation.  
**Scope:** hypothetical two-state expected occupancies plus an external encrypted companion software trial.  
**No biological sample or independent protein-family inference is planned.**

## Model and assignments

Use the T36 Marcus parameter set, zero driving force and the T61 response encoder. For each nominal virtual-anchor separation `d` in `{4, 5, 6, 8, 10}` Å, calculate equal directional rate `k(d)` and relaxation time `τ(d)=1/(2k(d))`. The 5 Å model is the reference clock. The five protein files are prior-exposed T68 development entries: 1HRC, 1UBQ, 1TSR, 4ZAU, and 6PXV. For each file apply the existing nearest-Cα-pair-to-5-Å selector restricted to 4–6 Å. These are file anchors, not assigned cofactors or redox centers.

Five UTF-8 messages are fixed and equal length at 14 ASCII bytes each:

1. `Gray & Winkler`
2. `Rudolph Marcus`
3. `electron relay`
4. `tunneling path`
5. `redox coupling`

The message list is public demonstration text, not a biological codebook. Each message is paired with each of the five hosts once for 25 fresh transport attempts. Use AES-256-GCM, no compression, no forward error correction, one ephemeral AES key and a separate ephemeral HMAC key for the run, and a unique 12-byte nonce per message-host attempt. Do not save either key. Keep ciphertext and public attempt metadata; do not persist full sidecar records. Each clean attempt must test an incorrect HMAC key, an alternate host file, and one missing sidecar. A control is evaluated against the appropriate rejection/failure endpoint and is never counted as another clean message attempt.

## Clock schedules and readers

Let `u_j` be 64 linearly spaced values from 0.001 through 0.2, inclusive. The absolute schedule is `t_abs,j = u_j τ(5 Å)` and is identical for every assumed distance. The scaled schedule is `t_rel,j = u_j τ(d)`. The physical timestamp field is kept separate from the 64 occupancy values.

For the scalar reader, use zero-based sample index 32, selected before outcomes. Decode initial state with threshold 0.5; exact ties abstain. The full-trace reader uses all 64 corresponding samples and the same threshold on the mean signed displacement from 0.5. No best-index search is confirmatory. The rate-aware reader searches the declared distance grid; the fixed template is the 5 Å trace and cannot inspect per-case distance/rate. Report bit decisions separately from rate-grid decisions.

## Sensitivity grid and noise

Cross distance `{4,5,6,8,10}` Å, clocks `{absolute, scaled}`, precision `{float64, 6 decimal places, 4 decimal places, 2 decimal places}`, noise SD `{0, 0.005, 0.02, 0.05}` occupancy units, and starting labels `{0,1}`. Draw 500 paired synthetic noise vectors per cell from a standard normal generator with master seed `157159`. Use the same standardized vector for paired methods, clocks, labels, and distance settings at each draw index. Noise is independent additive Gaussian error at each observation, followed by clipping to `[0,1]`, then the declared rounding. At SD 0, retain the planned rows but label them deterministic repeats, not independent observations. The SD values are illustrative sensitivity settings, not calibrated instrument noise.

## Outcomes and analysis rules

Primary descriptive endpoints are initial-bit accuracy, abstention/coverage, rate-grid accuracy where physical time is admitted, within-label template gap, cross-rate collision under scaled-only inputs, and complete transport recovery/control behavior. Pair differences by setting and draw. Count independent structural units as zero for population inference and count the five hosts only as previously exposed files. Report finite synthetic draw counts and Wilson intervals only as conditional simulation summaries. Do not call those intervals protein-population uncertainty. No multiplicity-adjusted significance or general superiority test is planned. A missing pair stays missing. No replacement after a failed attempt. Report every failure stage, actual runtime and bytes.

The T159 information views are occupancy-only, occupancy plus physical timestamps, and timestamps-only. Rate information is attributed to the timestamps if timestamps-only distinguishes the schedule. The T160 contrast uses the preselected index versus all 64 values on matched noise draws. The T161 analysis owns the full crossed sensitivity grid. T162 reports response-reader controls separately from fresh encrypted companion transport.

## Stop and deviation rules

Do not run if T158 fails its independent analytic fixture or access audit. Preserve any failed, interrupted or duplicate transport assignment. A malformed PDB or a site-selection failure remains a failed assigned host and does not trigger replacement. A protocol change requires a new version and freeze digest before new outcomes. Historical T61/T68/T108 rows are comparison context, never pooled into this design.

## Hypothetical cases checked before release

- Equal models under the same `u` grid should have identical expected occupancy vectors.
- A discordant absolute-time model can differ at fixed timestamps when rates differ.
- A clipped/rounded observation may become a tie and is scored as an abstention.
- An unavailable timestamp field cannot be imputed from the known rate label; mark its rate endpoint unavailable.
- A wrong key, host mismatch, or removed uncorrected sidecar must fail the declared transport check.
