# T187 — Authenticated source/reference records

[`verify_source_records.py`](verify_source_records.py) creates one authenticated record for each T184 pair. The new [`source_record.py`](../../../src/markgray/hopID/source_record.py) public API binds the payload to both the original prediction bytes and reference bytes, their SHA-256 digests, source ID/version, reference ID, structural descriptors, and explicit unavailable ET fields.

All eight records decoded with matching source and reference files. Each rejected a one-byte-changed prediction and a one-byte-changed reference. The results and hashes are in [`record-verification.csv`](record-verification.csv); wire records are in [`records/`](records/).

The descriptors include the T185 protein-coordinate metrics. Cofactor geometry and rate fields are JSON null, and the model-parameter status states that the protein-only input provides no ET parameters. This verifies file association and record integrity only. It does not authenticate the scientific accuracy of an AlphaFold prediction or predict chemical behavior.

The checked-in script key is a reproducible demonstration fixture, not a secret credential or a deployment key. Production use requires the application's independently managed secret key.
