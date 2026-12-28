# T162 · Hopping, template and static-carrier comparison

**Reviewer:** Codex implementation agent. The row-level outputs were independently rechecked by T163's standard-library replay; no separate human operator or experimental reviewer participated.

## Response reader

On the frozen synthetic grid, the one-sample threshold, full-trace threshold, fixed 5 Å template and rate-aware five-distance template all decoded the initial label in 160,000/160,000 draw rows, with no label ties or abstentions. Rate results differed: the absolute-time trace distinguished the assumed distance in the noise-free float64 cells; the scaled occupancy-only trace had five-way distance ties. Because the bit task is at ceiling, these observations do not demonstrate a recovery advantage for the full or rate-aware reader. `template-pairs.csv`, `template-summary.csv`, `reader-pairs.csv`, and `discordance.csv` preserve the matched draws.

`response-reader-summary.csv` is a deterministic summary of the T160 ledgers for each clock and reader. It reports conditional Wilson intervals, label abstentions, rate/template ties, paired disagreement with the scalar reader, observations per symbol, visible float64 array sizes, and per-cell timing. These intervals condition on the frozen synthetic draw grid and are not protein-population intervals. The memory figures are exact sizes of the visible observation/template arrays; process peak RSS was not measured. The scalar threshold uses one 8-byte observation per symbol; full-trace readers use 64 observations (512 bytes), with 2-template and 10-template arrays reported separately.

## Fresh message transport

The first, unpaired E8 wave carried the five fixed 14-byte messages on five previously exposed T68/T63 development structures. It recorded 25/25 exact recoveries and 75/75 expected negative-control failures. T162 v2 then generated 25 new message-host frames and carried each identical 54-byte logical AES-GCM frame through both E8 and a compact static companion. It recorded 25/25 exact recoveries per carrier and 150/150 expected negative-control failures across the two carriers. No v1 attempt was replaced. The static v2 arm is a newly implemented compact authenticated frame control and is not the T68 static-response method.

In the paired v2 run, E8 carrier wires ranged from 1,411,666 to 1,416,169 bytes, with a mean of 1,414,064.88 bytes. The static carrier was 342 bytes per pair. The mean E8 wire was about 4,135 times larger for this implementation and frame. The host PDB bytes are charged separately in `resource-ledger-v2.csv`; carrier bytes do not include them. Both arms use the same GCM frame and HMAC key per pair. The large E8 overhead is serialized response-sidecar cost, not a payload-size difference.

The static arm carries no kinetic estimate. These finite software runs support exact message transport and control behavior for the declared files and inputs. All five structures were used previously in development; the experiment adds no independent family or population evidence. No physical electron transfer, redox state, or biological utility was measured.
