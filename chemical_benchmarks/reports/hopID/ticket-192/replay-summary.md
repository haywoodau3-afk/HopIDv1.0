# T192 — Evidence replay and integrity ledger

[`replay_evidence.py`](replay_evidence.py) independently orchestrates a fresh local rerun of the T175, T180, T182, T183, T185, and T187 analysis scripts. Its new ledger is separate from the 19 historical checks. Run outcomes are in [`script-replay.csv`](script-replay.csv), input and regenerated-output hashes are in [`artifact-hashes.csv`](artifact-hashes.csv), and stdout/stderr logs are in [`replay-logs/`](replay-logs/).

The replay completed all six scripts with exit code zero. All eight T184 prediction/reference file hashes matched the curated manifest. T185 regenerated eight pair rows; T187 regenerated eight valid source/reference records. T175 regenerated its one pair result. T180/T182/T183 also regenerated their results and timing tables.

Carrier timing fields are machine- and run-dependent, so their output hashes are recorded as replay observations rather than frozen equality checks. No input seeds are used by the deterministic coordinate and HMAC analyses; the T187 HMAC key is a fixed demonstration fixture. No independent scientific reviewer or new rate dataset was introduced by this replay. The protocol still supplies no eligible ET holdout groups.

## Reproduction command

```bash
.venv/bin/python reports/hopID/ticket-192/replay_evidence.py
```
