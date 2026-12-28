# T154 · Reconciliation and discrepancies

## The worked E8 example

T61 encodes the 13-byte UTF-8 message `MEET AT 09:30` in a 53-byte logical frame, producing 424 one-bit sidecars. The retained audit ledger reports 1,384,838 sidecar bytes plus an 880-byte envelope, for 1,385,718 companion wire bytes. The host PDB is 111,213 bytes and is not included in that companion total. The associated package total, if the host is sent, is 1,496,931 bytes. These are serialized external records paired with an unchanged 1HRC file, not recovered coordinate bits.

The historical 18/18 clean conditions, 12/12 encrypted tamper rejections, 12/12 non-FEC first-record erasure failures, and 6/6 Hamming erasure recoveries have separate denominators. The Hamming cases erased 1,000 records in aggregate. The T61 uncorrected-erasure row was added by T135 and must remain visible.

## T61 and T108 are separate runs

T108 is a separate locked replay on the same 1HRC host with fresh ephemeral keys/nonces. Its reported `MEET AT 09:30` AES-GCM no-compression wire total is 1,385,964 bytes, 246 bytes above T61. These are observed run totals, not a corrected value. The output contains fresh ciphertext bit patterns and serialized response records. The retained reports do not provide a per-field byte attribution sufficient to assign all 246 bytes to one source, so this reconciliation records the difference without reverse-engineering an unsupported explanation.

T108's first signed-metadata call on 1UBQ has an unavailable outcome after a later report-path error. Its complete retry is a separate attempt. Neither the retry nor any new T162 transport run fills the historical missing outcome.

## T68 and the separate two-byte discrepancy

T68 v2 has five selected host rows and three leakage components. Each of signed metadata, static response and HopID reports 5/5 exact host recovery; all three components tie across arms. This is a selected development comparison, not independent-family validation. The same 1HRC appears in T61/T108 and T68, so the results remain separate.

T135's independent correction review found a two-byte prose/row discrepancy in T108's T68 retry summary. The retained CSV maximum is 1,388,345 bytes for 6PXV, while the prose maximum is 1,388,343 bytes. Keep the row-level maximum as the recount value and preserve the prose discrepancy in the historical record. Do not silently edit either source artifact.

## Provenance and replay

`historical-ledger.csv` is a curated summary of retained rows, not regenerated raw evidence. `source-digests.json` fingerprints the files used. T61/T108 protocol and runner versions differ by replay context; T68 values come from its retained v2 output. No historical cryptographic key or message was recovered or persisted by this ticket.
