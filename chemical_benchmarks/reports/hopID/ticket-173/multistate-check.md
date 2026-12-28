# T173 — Multistate pathway check

## Public API

`markgray.hopID.hopping.propagate_population` accepts a finite conservative column-generator and a probability vector. It computes (p(t)=e^{Qt}p(0)), checks that off-diagonal rates are nonnegative and each generator column sums to zero, and rejects invalid initial populations. The function supports a two-state generator as a limiting case.

## Independent worked case

Two hypothetical irreversible routes lead from a source state S to a product D:

- Route A: S→A at 2 s⁻¹, then A→D at 1 s⁻¹. Its independent mean first-passage time is (1/2+1=1.50) s.
- Route B: S→B at 1 s⁻¹, then B→D at 4 s⁻¹. Its independent mean first-passage time is (1+1/4=1.25) s.

At 1.5 s, the computed product populations are 0.6035 for route A and 0.7033 for route B. The path ranking agrees with the independently calculated mean first-passage ordering. These are illustrative rates and states. They do not come from a measured HopID protein and are not evidence of an empirical pathway ranking.

## Checks

The tests in [`tests/test_hopID_hopping.py`](../../../tests/test_hopID_hopping.py) verify nonnegative populations, total-probability conservation, the initial condition, the asymmetric two-state closed form, and the independent path ordering. The approved public API and test seams were used. Current test result: `3 passed` in the targeted file.

## Limits

This small check establishes that the existing numerical propagator behaves correctly for a conservative four-state-style pathway represented as separate three-state generators. It does not validate the Marcus inputs, electron-transfer state assignments, path energetics, or actual protein rates. The stronger T174 benchmark remains blocked by the absence of an eligible independent holdout.
