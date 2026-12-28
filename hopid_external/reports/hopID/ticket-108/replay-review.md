# T108 · External-carrier replay review

**Review date:** 2026-12-22 UTC · **Source revision:** `47a69c5106377293a6164bb2668dd261f14865a0` · **Reviewer:** ticket implementer; no second reviewer was assigned
**Status:** open · blocked by one unreconciled partial T68 invocation

T61 E8 completed in a disposable copy and a separate T68 v2 retry completed under the frozen locked environment. The ticket remains open because the first T68 launch reached a signed-metadata decode call, then lost its outcome when report serialization failed. The frozen v2 protocol does not define that later replay as a replacement for the partial invocation.

The retained outputs are [E8 case ledger](e8-replay.csv), [T68 host-arm ledger](carrier-comparison.csv), and [T68 component summary](component-summary.csv). They contain aggregate outcomes and costs only. The disposable replay trees, generated keys, nonces, message bytes, and carrier/attempt files were removed after reconciliation.

## Inputs and boundaries

- T61 frozen E8 runner, nested `uv.lock`, and canonical 1HRC PDB. Its SHA-256 was `7d2156aa30fa67f181f5bd283ed49c1a69941fa231c04a23e7f1c9bb7078fc0c` both before and after replay.
- T68 v2 frozen protocol, nested locked runner environment, and the five checksum-pinned public host files: 1UBQ, 1HRC, 1TSR, 4ZAU, and 6PXV.
- T61 lock SHA-256: `6b2efd307afa4b9a0b814d90e65be0ca5fe6e72fa979a09a1f1373166072283a`. T68 v2 protocol SHA-256: `4241ea8718755aca6f846e6290b1c14fcf1c4a8d52e8a5eca6085081f1e8aad9`; runner SHA-256: `8ef0680c734b3c5ce5b6001e62534ae251026226478df571d0ad5d2b3a94bc4d`.
- E8 retained its frozen payload seed `37037` and generated fresh ephemeral keys/nonces. Each T68 launch generated new synthetic 13-byte messages, keys and nonces per component plus a temporary Ed25519 signer; those random values were not included in the retained CSVs.
- T61 and T68 historical results were read only for reconciliation. Their saved rows are not counted as fresh observations.
- T68 components remain `core-controls` (1UBQ, 1HRC), `lung-egfr-tp53-context` (1TSR, 4ZAU), and `insulin-receptor-cross-disease` (6PXV). The E8 1HRC result is reported separately from the T68 1HRC arm.

## Execution record

### E8

An initial disposable-copy setup stopped before the runner because the copy omitted the required sibling `evidence/1hrc.pdb`. No E8 conditions or keys were created in that setup. I copied the checksum-pinned host into the disposable tree and then ran:

```sh
MPLCONFIGDIR=/private/tmp/hopid-t108-e8.eJNpYL/mpl MPLBACKEND=Agg \
uv run --offline --frozen --group dev python run_e8_replay.py
```

The locked CPython 3.12.16 replay completed with 18 conditions, 18 exact clean recoveries, and 12/12 encrypted tamper rejections. Its output was kept only long enough to reconcile the CSV; the raw JSON contains fresh ciphertext and nonce values and was not retained in this ticket.

### T68 v2, first launch

The first launch used the frozen runner but passed an output path outside the repository root. T68 generated its fresh synthetic inputs and carriers; for the first host (`1UBQ`, `core-controls`) it wrote the signed-metadata carrier and invoked `decode_arm`. It then raised at `artifact.relative_to(ROOT)` before saving the host-arm outcome or running controls:

```text
ValueError: '/private/tmp/hopid-t108-t68.Bqfu5r/output/fixtures/development-v2/carriers/core-controls/1UBQ/signed_metadata.jsonl' is not in the subpath of '/private/tmp/hopid-ticket-108'
```

I removed that transient output before realizing the decoder had already been called. The exact recovery outcome is therefore unavailable; it is neither an exact recovery nor a failure. No control attempt from this launch was reached. The separate unavailable row in `carrier-comparison.csv` records this invocation and its error. A later run used fresh material and is not substituted for this missing outcome.

### T68 v2, complete retry

The complete retry used a separate fresh synthetic message/key/nonce set and temporary Ed25519 signer. Its output root was inside the isolated ticket worktree so the frozen runner could serialize repo-relative paths. Command:

```sh
uv run --offline --project reports/hopID/ticket-61/replay --frozen --group dev \
  python reports/hopID/ticket-68/run_development_comparison_v2.py \
  --output /private/tmp/hopid-ticket-108/reports/hopID/ticket-108/.t68-run
```

The runner reported `development_only_completed; comparative_claim_open`, with five hosts and three groups. Using `reports/hopID/ticket-68/validate_multihost.py`, I called `validate_protocol(protocol, root)` and `validate_report(report, root)` against the transient report; both returned empty error lists. Validation covered protocol/source digests, retained per-host arm/control rows, frame identity within groups, group denominators and intervals, carrier cap, and false-accept recount. The raw output tree was removed after the permitted aggregate rows were written below.

## Reconciled outcomes

### E8 on one unchanged host

- All 18 frozen payload/arm/compression conditions recovered exactly. This is one 1HRC host demonstration, not 18 independent structures.
- All 12 encrypted tamper controls rejected. The no-FEC cases failed after the first sidecar erasure; all six Hamming(7,4) cases recovered after one erasure per block. The recorded erased-sidecar totals sum to 1,000.
- For the meaningful, uncompressed AES-GCM case, the 53-byte logical frame used 424 ordered sidecars and 1,385,964 companion-wire bytes, versus 1,385,718 historical bytes (+246). Those 424 records are ordered carrier records for one frame; they are not 424 temporal observations.
- The unchanged 1HRC digest matches the historical host. Across all 18 conditions, fresh serialized-wire deltas ranged from -4,100 to +2,542 bytes; fresh ciphertext, nonces, and authentication tags change the serialized output. The case ledger records each archived and replayed byte total. No population interval is available for this one host.

### T68 selected development comparison

Independent recount of the completed retry found 15/15 exact host-arm recoveries, 5/5 hosts per arm, and 3/3 group successes per arm. All three leakage components tied across all arms. Each arm had 30 attempted controls (six per host), all rejected; false accepts were 0/10 per arm for wrong-key and unmarked-host controls.

All 15 carriers met the frozen 1,400,000-byte cap. HopID carrier sizes ranged from 1,386,395 to 1,388,343 bytes; host bytes remain charged separately. The report gives per-host carrier and host-plus-carrier bytes. Signed-metadata and static-response sizes matched the archived run; HopID serialized sizes varied by -957 to +1,034 bytes across the five hosts. Fresh carrier sizes and runtime are run-specific. Mean encode / verify-decode seconds in the retry were 0.005239 / 0.005382 for signed metadata, 0.000184 / 0.000198 for static response, and 0.014498 / 0.043305 for HopID. The corresponding archived means were 0.005840 / 0.005790, 0.000197 / 0.000200, and 0.014347 / 0.042932. These are descriptive timings from separate executions, not a matched timing test.

The exact two-sided 95% Clopper–Pearson interval for each arm's 3/3 selected-group recovery is 0.2924–1.0000. It describes these three selected T63 components and is not a population interval. The tied exact-recovery outcomes do not show a HopID advantage or equivalence. The joint p53/EGFR component remains one group.

## Open condition and restart

The completed retry satisfies the frozen T68 comparison counts and controls, but it does not restore the missing outcome from the first partial launch. T108 stays open until the frozen protocol is amended in a new revision to define how a run interrupted after a reader call is handled and whether a subsequent complete run can replace it for ticket completion. Any such revision must retain the first invocation as outcome unavailable and keep the fresh retry separate. The reviewer must then confirm the protocol amendment and both run records before closure. No additional scientific outcome is inferred from the lost call.

The completed replays support only the bounded external-carrier conclusions above. They do not establish coordinate-only recovery, intrinsic recovery, physical electron transfer, population performance, or system-level confidentiality.
