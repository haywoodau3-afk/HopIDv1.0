# T183 — Five carrier comparison

## Matched task

[`compare_five_carriers.py`](compare_five_carriers.py) runs five authenticated records over the same local 1JZF host, message frame, message ID, key, and six-significant-digit numerical precision. Arms C and D each carry 50 response samples. The two-state rates are synthetic demonstration inputs. The 16.596678 Å distance is the deposited Cu–Ru center distance. Pairing a real coordinate file with synthetic rates tests carrier behavior only and does not establish a physical rate for that structure.

| Arm | Record bytes | Median encode/decode | What the record preserves |
|---|---:|---:|---|
| A — message only | 361 B | 0.0617 / 0.0617 ms | Message frame and authenticated host association |
| B — static ET descriptor | 504 B | 0.0641 / 0.0644 ms | Message, distance, and assumed forward/reverse rates |
| C — physical-time trace | 1,512 B | 0.0926 / 0.0795 ms | Message and sampled response against seconds |
| D — normalized-time trace | 1,513 B | 0.0912 / 0.0785 ms | Message, normalized response, equilibrium and rate ratio |
| E — compact parameters | 503 B | 0.0633 / 0.0636 ms | Message, initial occupancy and assumed directional rates |

Every arm recovers its message and accepts only the bound host coordinates. The static ET and compact parameter records are within one byte of each other in this task. The trace records contain the full sampled response and cost roughly three times the compact records. These storage and timing results are task-specific.

## Information retained and lost

- A carries no explicit ET values. The coordinate hash establishes which file is associated with the message but does not carry chemical behavior.
- B carries the distance and assumed rates. It does not carry a sampled trace. A caller can reconstruct one from the message’s initial occupancy and declared rates.
- C carries a physical-time response. Under the two-state model and a sufficiently informative time grid, rates can be estimated, with error depending on trace sampling and noise.
- D carries a normalized-time response. It preserves equilibrium and directional rate ratio but loses the absolute rate scale.
- E stores the initial occupancy and both assumed rates and reconstructs a response at caller-supplied physical times. It does not copy a sampled trajectory.

The exact message and authentication successes are ties for this synthetic test. They do not demonstrate equivalence of the carriers. No measured kinetic data, physical structure perturbations, pathway reversals, or uncertainty propagation are included in this comparison. The result supports an engineering tradeoff only: a compact parameter record can preserve a declared model with less storage than the equivalent trace. It does not show a kinetic-carrier advantage over the static authenticated record.

## Reproducibility

Arm outputs are in [`carrier-arms.csv`](carrier-arms.csv). The test set used during this work passed `20 passed` across the kinetic model, carrier, structure-metric, hopping, and two-state modules.
