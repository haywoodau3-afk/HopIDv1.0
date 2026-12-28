# T158 · Analysis source provenance deviation

T157's manifest was created before outcome generation and covers the written protocol, design table, analysis plan, T36 Marcus settings, T37 frozen protocol, and E8 model/codec source. The new T153 analysis runner and its small reader module were not yet present and therefore were not included in that pre-outcome manifest.

After the first deterministic run, analysis code was extended to emit the planned fixed-template/rate-aware comparison and local timing summary. An independent review then found that T159's absolute occupancy-plus-timestamps view flag was too narrow. The code was corrected and the final seeded outputs were regenerated. Core trace and decision rows remained identical under the same seed; the corrected information flag and new summary fields are in the final outputs. The first intermediate output was not retained as the final artifact.

The T162 v2 matched static-carrier arm has a separate manifest created before its new paired frames. The missing T159–161 executable hash in the earlier design freeze is not backfilled or described as if it had been frozen. Source hashes and the final output manifest are supplied for replay. This provenance limit is one reason the simulated results are descriptive rather than a confirmatory experiment.
