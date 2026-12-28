# T135 prospective policy for interrupted invocations

This policy is prospective. It describes evidence capture for future runs and does not reclassify or repair any prior invocation. In particular, it leaves the first T108 1UBQ signed-metadata outcome unavailable and leaves the later complete retry separate. T108 stays open until its own frozen protocol revision and review conditions are met.

## Status vocabulary

Record execution stages independently. The following values describe the evidence present, not scientific performance:

| Status | Meaning |
|---|---|
| `not_invoked` | A frozen gate or preflight stopped before the reader call, with a durable record showing the call was not entered. |
| `invocation_started` | A write-ahead start event was durably recorded; the reader call may have begun. No terminal reader outcome is yet evidenced. |
| `completed_success` | The reader returned a complete result and its output digest and status were durably committed before report assembly. |
| `completed_failure` | The reader returned an observed failure result, such as an incomplete frame. Preserve the actual stage and reason. |
| `outcome_unavailable` | Invocation is evidenced, but no durable terminal result exists. Do not infer success or failure. |
| `postrun_report_failure` | Reader outcome was already committed, but later serialization or reporting failed. Preserve both records. |

If an invocation-start event exists without a terminal event, retain it as an invoked attempt with `outcome_unavailable`. A report-generation error after the reader returned must not erase a committed reader outcome. If a failure happened before invocation, use `not_invoked` only when the event log supports that conclusion.

## Durable event protocol

1. Before opening study inputs, create and validate a write-once run directory and report destination. Check path containment, permissions, available disk space, protocol/build identifiers, and input digests before invoking a reader. This directly prevents the T108 sequence where a reader was called before a later repo-relative path conversion failed.
2. Assign a unique run ID, attempt ID, and invocation ID. Append and flush a start event before the call with protocol revision, arm, input identifiers/digests, build digest, environment lock digest, and UTC timestamp. Do not write private payloads, keys, or plaintext into the public event log.
3. Invoke the reader once for that invocation ID. Immediately after return, write the stage, exit status, bounded error category if applicable, output location, output digest, and end timestamp to an append-only attempt record. Flush the result record before joining evaluator truth, building summaries, or serializing a report.
4. Record report construction and serialization as separate stages referencing the already committed attempt record. If report generation fails, retain the attempt record and append the reporting error; do not rerun or overwrite the attempt to make a report complete.
5. Hash the append-only journal, attempt outputs, protocol, build, and inputs in the final manifest. Keep every event, including startup failures, decoder failures, missing outcomes, exclusions, and retries. Summaries must be reproducible from these rows.
6. If a retry is allowed under the frozen protocol, assign new run/attempt/invocation IDs, set `retry_of` to the original attempt, retain fresh-input/build identity and its own result, and preserve the prior status. Never overwrite, relabel, or silently replace an unavailable outcome. Freeze before allocation whether unknown outcomes remain in the primary denominator, how they affect sensitivity analysis, and whether an explicitly justified replacement can be assigned; report original and replacement counts separately.

## T108 application and restart boundary

The first T108 launch reached the signed-metadata reader call on 1UBQ and then raised during output path serialization. Its exact read outcome is not in the retained artifacts; classify it as `outcome_unavailable`. No control attempt was reached. The completed retry has five host rows per arm and three group rows, produced with fresh material; it is a distinct run and contributes only its own saved rows. It does not fill the first invocation's missing outcome.

This T135 policy is not the required T108 protocol amendment. T108 remains open until a new version freezes the relevant interrupted-call and replacement rule and an independent review confirms the amendment alongside both preserved run records. No T108 experiment is restarted or extended by this report.

## Scope limits

This is a proposed evidence-recording policy, not a qualification result for an execution system. It does not create a performance value for an unavailable call, authorize a replacement sample, change any frozen denominator, or infer an outcome from deleted temporary files. T137 remains responsible for qualifying execution/evidence recording before a future benchmark run.
