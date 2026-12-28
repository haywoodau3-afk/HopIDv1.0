# T172 · Asymmetric two-state relaxation

## Model

Let `k_f` denote the 0→1 rate and `k_r` the 1→0 rate, both in s⁻¹. If `p(t)` is the state-1 probability,

\[
\frac{dp}{dt}=k_f(1-p)-k_r p = k_f-(k_f+k_r)p.
\]

For `k_f + k_r > 0`,

\[
p_{eq}=\frac{k_f}{k_f+k_r},\qquad
p(t)=p_{eq}+(p_0-p_{eq})e^{-(k_f+k_r)t}.
\]

The implementation is exposed as `markgray.hopID.kinetics.asymmetric_two_state_occupancy`. It validates probability bounds, finite nonnegative rates, a positive total rate, and finite nonnegative strictly increasing sample times.

## Independent worked example

For `k_f = 0.03 s⁻¹`, `k_r = 0.01 s⁻¹`, and `p_0 = 0.2`, the equilibrium is 0.75 and the relaxation rate is 0.04 s⁻¹. At `t = ln(2)/0.04 s`, the response is halfway from 0.2 to 0.75, giving 0.475. At long time it approaches 0.75. The package test uses these fixed analytical values.

For equal rates `k_f = k_r = k`, `p_eq = 1/2` and `k_f+k_r=2k`. With `tau=1/(2k)`, the result reduces to `1/2 + (p_0-1/2) exp(-t/tau)`, matching the T155 symmetric model.

## What is identifiable

- With exact time-resolved occupancy, known time units, and a non-equilibrium initial state, the relaxation curve can identify the sum `k_f+k_r` and the equilibrium fraction `k_f/(k_f+k_r)`. These jointly determine both rates under this two-state model.
- A steady-state measurement can identify the rate ratio through `p_eq`, but not the common rate scale.
- If `p_0=p_eq`, the observed trajectory is constant. It cannot identify either rate from that observation, even if measurements are noiseless.
- If time is rescaled by the measured relaxation time, the common rate scale is removed from the exponential. A normalized trace can still carry the equilibrium fraction and initial value, but not the sum of rates in physical units.
- A one-state boundary case with one rate zero has equilibrium 0 or 1. The nonzero rate remains inferable from a suitable non-equilibrium transient with physical timestamps, but the zero rate is not estimated from observations that never visit its source state.
- These are identifiability statements conditional on the specified two-state model and observation method. They do not identify real protein redox sites or establish physical electron transfer.

## Verification

The public package function was tested at the public API seam. Tests cover the asymmetric worked example, the equal-rate reduction, rejection of a zero-rate model, and invalid directional rates or sample times. Red-to-green replay completed with four targeted tests passing.

## Limits

This is an analytical model validation. No experimental trace, protein structure, redox assignment, or rate measurement is involved.
