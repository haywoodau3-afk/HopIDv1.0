# T155 · Two-state observation limits

## Model and solution

Let `p(t)` be occupancy of state 1. State 0→1 and 1→0 each occur at rate `k > 0`, so

`dp/dt = k(1-p) - kp = k(1-2p)`.

For initial occupancy `p(0)=b`, separation of variables, or direct substitution, gives

`p(t; b,k) = 1/2 + (b-1/2) exp(-2kt)`.

The equilibrium is `1/2`. The nonzero generator eigenvalue is `-2k`, so the relaxation time is `τ = 1/(2k)` and dimensionless time is `u=t/τ=2kt`. Therefore

`p(u; b) = 1/2 + (b-1/2) exp(-u)`.

The initial states `b=0` and `b=1` are preserved at `t=0`. For either label the trace tends to `1/2` as `t→∞`. Occupancy stays in `[0,1]`. At early times, `p(t)=b + k(1-2b)t + O(t²)`. These units require `k` in s⁻¹, `t` and `τ` in seconds, and `u` dimensionless.

## Identifiability

For any `c>0`, the two parameter sets `(k,t)` and `(ck,t/c)` give the same `p`, because they have the same `u`. In particular, at the E8 schedule `t_j=u_j τ`, every positive value of `k` produces exactly the same noiseless normalized occupancy vector for each fixed initial label. Two distinct rates therefore collide when the reader receives only the normalized vector. If the reader also receives physical timestamps, the schedule is no longer rate-free: the timestamps themselves scale as `1/k`. Under the frozen schedule and exact assumed model, timestamps can reveal the chosen rate scale. This is schedule metadata, not rate information retained in normalized occupancy.

For `b∈{0,1}` and any finite `u≥0`, the two label templates are separated by `Δ(u)=exp(-u)`. A noiseless threshold at `1/2` classifies either initial state for every finite `u`. At `u→∞` the gap vanishes and the limiting value is a tie. If occupancy is rounded to `d` decimal places with ties rounded symmetrically, both labels round to `0.5` once `exp(-u)<10⁻ᵈ`. This is a precision collision, not exact equality of the unrounded finite-time solutions. At the fixed scalar index `j=32` in the 64-point grid from `0.001` to `0.2`, `u≈0.102079` and the gap is about `0.902958`.

At `k=0`, `τ` is infinite and scaled time is undefined. The solution is instead `p(t)=b` for finite `t`; the initial label persists and no relaxation occurs.

## Unequal-rate qualification

For forward rate `a>0` and reverse rate `r>0`, `dp/dt=a(1-p)-rp`. The stationary occupancy is `π₁=a/(a+r)`, the relaxation rate is `a+r`, and

`p(t)=π₁+(b-π₁) exp(-(a+r)t)`.

Writing `τ=1/(a+r)` gives `p(u)=π₁+(b-π₁)exp(-u)`. The full scaled response can now depend on the rate ratio through `π₁`; unequal rates do not imply that every pair of models collides. But multiplying both rates by a common positive constant leaves `π₁` unchanged, so their scaled traces still collide. The absolute rate scale remains unidentifiable without physical time or another scale-sensitive observable.

## Verification

The analytic expressions were independently checked by substitution into the differential equation and by a separate standard-library numerical integration test. `reference-cases.csv` records endpoint, scaling, precision, and unequal-rate examples. The test checks conservation/limits and that common scaling changes absolute-time predictions but not scaled predictions. This is a deterministic model identity, not a claim about measured electron-transfer kinetics.
