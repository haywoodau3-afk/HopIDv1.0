# T158 · Reader access and execution audit

## Intended reader views

The bit reader receives an occupancy value or 64 occupancy values only. The rate-aware reader receives the declared trace and its permitted clock view. The scaled-only view contains the dimensionless grid and occupancies but no physical timestamps, distance, rate, host identifier, true label, or label-bearing filename. T159 separately opens physical timestamps and timestamps-only as declared observations; these fields are not silently present in the occupancy-only arm. Evaluator truth, the known distance label, and noise draw index are held in the output ledger and do not enter the scalar/full classification functions.

The E8 transport recipient receives the selected unchanged PDB bytes, ordered sidecars, frame header, and its separate ephemeral AES-GCM and HMAC keys. The public message/host run does not save keys. An external observer can read the PDB, JSON header, record count, ordering, sidecar contents, and wire length. AES-GCM is used for the payload bytes; HMAC authenticates individual sidecars. This is not a system confidentiality or key-management test.

## Access boundary observed

The implementation read the T61 E8 source and protocol, the T36 assumed parameter config, and the five T68/T63 prior-development PDB files named in T157. The simulation runner read only its frozen design and parameter file. No coordID/protected reserve, local credential store, user key, live issuer, or remote service was opened by the experiment process. The install step populated a temporary locked environment; it did not change the project dependency files. This workstation audit is not an operating-system isolation proof.

## Fixture checks

The 17 focused pytest checks exercised the analytic and reader seams plus synthetic byte fixtures. Failed and missing controls remained explicit. `validate_fixtures.py` also repeated the frozen seed, checked attempt-key uniqueness and both clock arms, and rejected a truncated temporary CSV fixture. The analysis runner writes complete CSV artifacts after constructing each result set; the reconciliation verifies expected row counts and unique keys. A partial or interrupted file is not counted as complete unless its expected schema, count, and hash are present in the final manifest.

An independent reviewer found that one T159 summary flag marked the absolute clock plus timestamps view as non-identifiable, although its occupancy component still identifies rate. The flag was corrected, all final seeded outputs were regenerated, and the independent standard-library replay rechecked all 30 view rows. This correction is included in the final evidence; the initial intermediate summary was not retained as final output.
