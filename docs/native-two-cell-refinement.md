# Binding time-step refinement of the manufactured native two-cell control

The original BDF `.25` and `.125` limits were nonbinding: both produced the
same accepted history (`acb30227a06c52a1926989d4b0219f561487e66180453ca0b72fd59fc863da16`)
and actual maximum normalized time step 0.02184545169532559. They did **not**
verify time refinement. Preserve the original failed Radau and semianalytic
Radau reports; the independently qualified predictor Radau result is pinned
by SHA256 `6aab54a5f0dcf8f28802c6292e232e407d8a7bee977fe5b72b2dcff8d2c7df4b`.

Before running, freeze BDF limits `.01` and `.005`, both below the recorded
actual step. Keep exactly the previous physical initial states, duration,
common external pressure, source/model/rate/mass pins, tolerances (`1e-9`,
`1e-11`), native nonlinear inversion, and 5,000-call per-run cap. Independently
initialize the validated numerical predictor for each solve. The limits must
bind within 1e-10 relative; fine must have strictly more accepted steps,
smaller actual maximum and different accepted history. Require all original
full ledgers, 65/129 quadratures and endpoint audits and 1e-4 relative
endpoint comparison across BDF and against the prior qualified Radau.

| Quantity | BDF .01 | BDF .005 |
|---|---:|---:|
| actual maximum step | 0.010000000000000009 | 0.0050000000000000044 |
| accepted steps | 131 | 228 |
| native evaluations (all audits included) | 2207 | 3345 |
| accepted max global energy error | 1.0453e-7 | 1.0453e-7 |
| final global first law | 5.4453e-11 | 5.0391e-11 |
| final rest-mass ledger | 9.8011e-12 | 2.1128e-10 |
| independent per-cell energy | 7.0880e-10 | 2.6363e-10 |
| independent reaction-flux quadrature | 4.7734e-12 | 1.5761e-12 |
| independent endpoint inversion max | 2.8447e-14 | 3.1978e-14 |

Accepted history SHA256: coarse
`1b4a3a171cc90247999a1d9b443e7db80e14fec08cb39edff9e5ec56dcc8da44`,
fine `722c1618c85234f70d7c26b7c0e25c1697dfb9c4d876c3be7623fb206ceb6bf0`.
Both runs pass every predeclared gate and genuinely bind. Maximum endpoint
comparison coarse/fine 2.1878897e-10, coarse/Radau 2.0147688e-10,
fine/Radau 1.7312088e-11 (the comparison includes changes and work, not just
large absolute thermodynamic quantities). Report SHA256:
`3874e5f8e7083291bbb918ea5f37f5c772bc72a2cf3f093309bbfe6224086748`.

This is one time refinement of a deliberately manufactured two-cell model,
not an order-of-convergence claim. Bare reduced pp-I, candidate neutrino
convention, explicit conservative exchange, fixed pressure, original native
source support and previous negative physical/source gates are unchanged.
No real convective structure, full reaction network, MESA-equivalent EOS,
real stellar evolution or 1/3-Msun track validation. No default coupling.

Reproduce using `scripts/verify_native_two_cell_refinement.py` and the same
pinned external inputs specified in the previous predictor-control document,
with the prior predictor report as `--predictor-proof` and a fresh `--report`.
