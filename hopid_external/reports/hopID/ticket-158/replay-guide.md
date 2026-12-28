# T158 · Local replay guide

The locked dependency environment used for the results is at `/private/tmp/hopid-e8-ticket153-venv`. It is outside the repository and can be recreated from the E8 replay project:

```sh
UV_PROJECT_ENVIRONMENT=/private/tmp/hopid-e8-ticket153-venv uv sync --frozen --group dev
```

Focused fixture tests:

```sh
PYTHONPATH=reports/hopID/ticket-153:reports/hopID/ticket-61/replay/experiments/hopID/ticket-37:reports/hopID/ticket-61/replay/src MPLCONFIGDIR=/private/tmp/hopid-mpl-cache /private/tmp/hopid-e8-ticket153-venv/bin/python -m pytest -q reports/hopID/ticket-153/tests
```

Frozen kinetic investigations:

```sh
PYTHONPATH=reports/hopID/ticket-153:reports/hopID/ticket-61/replay/src /private/tmp/hopid-e8-ticket153-venv/bin/python reports/hopID/ticket-153/run_kinetic_investigations.py
```

Fresh AES-GCM message/host matrix:

```sh
PYTHONPATH=reports/hopID/ticket-153:reports/hopID/ticket-61/replay/experiments/hopID/ticket-37:reports/hopID/ticket-61/replay/src MPLCONFIGDIR=/private/tmp/hopid-mpl-cache /private/tmp/hopid-e8-ticket153-venv/bin/python reports/hopID/ticket-153/run_transport_matrix.py
```

The transport command generates fresh ephemeral keys/nonces. Its exact ciphertext and wire-byte totals can change on replay. It prints an attempt summary and writes public payload hashes, row outcomes, and wire digests without saving keys. The kinetic runner is seeded and deterministic. Replaying a report in place will replace its files; archive a copy first if side-by-side replay comparison is wanted. No experiment output includes a key.
