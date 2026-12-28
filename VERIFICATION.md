# Release preparation checks

Performed on disposable copies with Python 3.12.16 (pinned primary packages in requirements.txt).

| Check | Result |
|---|---|
| Independent external-record evidence check | 19/19 checks passed |
| Coordinate-only archive replay | 272 files verified; 4 studies; 342 write rows; 211 clean coordinate reads; aggregate matched |
| HopID-S independent table replay | 14,332 control rows and 348 matched contrasts verified. 19 confidence-bound floats differed by at most 1.11e-16 (permitted tolerance 1e-12); all other fields matched. |
| Chemical benchmark replay | 6 replay scripts executed successfully and 8 source/reference checksum pairs checked |
| Publication figure assembly | Main Figs. 1, 2, 3 and Supplementary Figs. S1, S2, S3 generated with the included code/assets |
| Credential-pattern screen | No matches to the screened common private key/token patterns in the selected text-based files. Not a substitute for author review. |

The original manuscript numerical data and evidence archives are retained unchanged. These checks document computational reproducibility of the provided archived evidence, not independent experimental validation, robustness to untested attacks, or functional conservation. Fresh E8 encryption and full Blender rerendering were not executed as part of this release check.
