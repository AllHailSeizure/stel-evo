# Deterministic initial-anchor native inversion seed: bounded Radau control

Research-only continuation of [the failed original coupled
Radau](native-mixed-two-cell.md) and [the validated semianalytic Jacobian
but still capped quadrature control](native-two-cell-jacobian.md).
Neither previous negative is discarded, and the original 0.1% numerical
MESA composition derivative gate remains false. This is an explicitly
separate physical-native manufactured equal-baryonic-mass two-cell bare
pp-I + common-pressure conservative molar/enthalpy exchange model; no
actual convection, hydrostatic structure, full-network weak physics, or
MESA matched stellar track. No default coupling or M3 issue closure.

Original capped ODE report SHA256 `6a6a8815690212be6e81a910f05c4550a7b98d29ff112866b3ae92152d2cc703`,
complete original instrumentation `3733802a47aac3773f7b49e1c006d4cfa5ae36cfff4da1c431e8438c3424a0a8`;
original semianalytic still-failed report `71ddf02ceecd69801045785a1073a004ada372360c5db6a77ff4e00ce742fafe`,
complete partial-accepted instrumentation
`24b5b0936941daf0217e06ad7bb24e55624051983e6fcaf6e353829b178aa456`.
The verifier authenticates both complete prior reports and explicitly
requires their original negative outcomes/stages. Original Radau cap
reached at maximum RHS trial τ=.573815475. Semianalytic validated Jacobian
reached accepted τ=1 and completed accepted-state audit at 4,686 native
calls, then cap5000 in required quadrature65. The new experiment does not
reduce validation, change any model constraints, increase cap or re-use
those prior numerical solutions as a starting physical trajectory.

## Fixed predictor is only a numerical guess

Use exactly the same frozen physical source inputs, state coordinates,
solver tolerance, source-support rectangles, native EOS, semianalytic
coupled RHS Jacobian, source call cap and complete independent validation
criteria. Compute independently for each cell the exact physical native
initial state (ρ_i0,T_i0, pressure and neutral enthalpy) and local implicit
pressure/enthalpy sensitivities `J_i=d(lnρ,lnT)/d(z_logD,z_He3,z_He4,z_H)`
from the previously verified semianalytic chain rule. The source fixed-ρ/T
composition parts use the same predetermined h2=5e−4; H coordinate and
native thermodynamic Jacobian analytic. Then the numerical Newton starting
guess, **not an EOS or physical state approximation**, is

`guess_i(z)= (lnρ_i0,lnT_i0)+J_i z[:4]`.

Fixed initial anchor and exact local state only. No previous trial/accepted
step as a moving guess, no interpolation, fit, bypass or warm use of
validation cache. The original exact native nonlinear P/H Newton residual
1e−13, iteration cap12, deterministic damping and strict global source
bounds all unchanged; if guess outside source-supported rectangle reject,
no clamping or fallback. Every returned thermodynamic state is still the
actual original native EOS solution after nonlinear inversion. The default
method retains exactly its original constant initial-reference guess; the
new explicit research seed must be supplied. Candidate independently
recomputes initial anchor sensitivities, with their native state calls
counted **inside** the same total 5,000 native calls. Independent validation
separate native evaluator/budget5000, no shared cache for the candidate.

## Frozen predictor parity and repeated Jacobian validation

Same four verification states as previous semianalytic experiment (not
solver seeds): true initial burn+mix, exact pure analytic midpoint τ=.5
with pure exchange RHS and separately with burn+mix RHS, previous qualified
BDF endpoint with burn+mix RHS. In all compare original fixed-start
nonlinear root vs new predictor-start nonlinear root vs independently nested
pressure/enthalpy root; ρ/T/E/P relative ≤1e−9; internal nonlinear residual
still ≤1e−13. Direct whole RHS predictor vs fixed-start non-stiff components
relative≤1e−6 with scale floor1e−8; logD stiffness check raw error reported
and effective coordinate error `|Δrhs|/max(|J_local_logD,logD|,1)` ≤1e−9
(rather than hiding huge stiff numerical derivatives behind an irrelevant
absolute threshold). Repeat all original independent whole RHS and native
composition partial centered FD gates with identical frozen steps, row /
non-stiff columns and separate logD/exchange blocks, exact zero unused
extent columns and source analytic rate slope check. If any fail, stop
before candidate, not select a more favorable seed or tolerance.

Only if every gate passes, same original coupled Radau maxτ=.125,
rtol1e−9, atol1e−11, same semianalytic callback already validated, all
original accepted-state physics gates, full Simpson65/129 molar/nuclear/H
exchange and native-pressure work quadratures, both independent nested
native endpoint/Cp/source parser checks, and 5,000 total native calls
including initialization and all audits. Compare to prior qualified BDF
endpoint within unchanged1e−4 method-control gate. Original BDF caps .25/.125
were inactive and history identical, so even a successful Radau here is
not a true BDF time refinement; a separate predeclared smaller-step study
is required. No source models substituted, no new physical parameters.

## Actual result: bounded independent method-control candidate qualifies

All four native predictor verification cases pass; separate validator 453
native state calls. Fixed-start vs predictor vs independent nested root
agreement ≤3.199e−14 relative (on source scalar states), non-stiff direct
RHS ≤1.793e−12 relative, logD effective coordinate ≤1.278e−14. Raw logD
absolute RHS difference ≤7.380e−4 at a stiff state; derivative-normalized
coordinate equivalent is reported explicitly, not claimed exact RHS
floating-point equality. Whole semianalytic RHS row/non-stiff parity
≤4.167e−8, whole FD step refinement ≤1.251e−7, original cross-logD and
rate-slope checks pass; zero unused extent columns. Native source
composition partial step convergence ≤3.078e−8. The independently checked
pressure/enthalpy roots remain the same, not the approximate seed's state.

The new original-protocol coupled Radau with explicit initial predictor
**completes all required gates within 3,833 original native state calls**
(including predictor, semianalytic source calls, quadratures, independent
endpoint audits). Same 750 RHS calls and 106 accepted steps as the preceding
semianalytic partial case; predictor reduces thermodynamic root cost, not
number of required scientific checks. Predictor exact native initialization
12 calls, max log displacement.00119382; no bounds or validation altered.
Candidate source accepted time-step history
`a80dea53a12aa2166063216c0e2bda1625e0da8e39bf7bc7f2f97b258549f552`, actual
max accepted τ-step=.014259279. Different purely numerical convergence
path, physical residual and independent checks remain constrained.

| Frozen original method control stage | Original | Semianalytic | Semianalytic + fixed predictor |
| --- | ---: | ---: | ---: |
| ODE + accepted-state native calls | cap5000 in ODE | 4686 | 3192 |
| Full 65-point quadrature completed | no | cap5000 | 3469 cumulative |
| Full 129-point quadrature completed | no | no | 3750 cumulative |
| Independent endpoint audits completed | no | no | 3833 cumulative |
| Overall bounded independent Radau candidate | **failed** | **failed** | **qualified** |

New final densities117.76318498912333 and117.79749298885099 g/cm³, final
T14,732,440.38707796 and14,728,445.866141202 K, heat1.106878604064533e12
and1.099176617325795e12 erg/g, work−1.099627471082855e12 and
+1.972707756202304e12 erg/g. No model changes used to improve agreement.

| Full candidate check | Max actual | Gate |
| --- | ---: | --- |
| Global baryon abs | 4.441e−16 | pass |
| Global charge abs | 2.763e−16 | pass |
| Global species abs | 9.092e−17 | pass |
| Independent per-cell species abs | 2.837e−14 | pass |
| Independent per-cell charge abs | 1.431e−14 | pass |
| Independent per-cell energy/exchange | 3.554e−10 | pass |
| Accepted global first-law scaled | 6.759e−8 | pass |
| Final global first law | 5.151e−11 | pass |
| Final global neutral rest release | 2.114e−10 | pass |
| Source pressure residual | 7.106e−15 | pass |
| Independent flux quadrature | 2.227e−12 | pass |
| Mix quadrature refinement scaled | 2.402e−8 | pass |
| Independent native pressure work quadrature | 1.362e−15 | pass |
| Independent nested endpoint inversion | 3.464e−14 | pass |
| Native Cp independent FD | 1.777e−9 | pass |
| Independent native parser | exact | pass |
| Species/enthalpy mix antisymmetry | exact | pass |
| Fixed isotope inventory, extent monotonicity | exact/positive | pass |
| Prior qualified BDF endpoint comparison | 5.782e−9 max | pass |

The bounded independent Radau efficiency method-control now qualifies for
this manufactured two-cell problem. Original two failed reports remain
unchanged and are not retroactively “passes”; original BDF max .25/.125
controls had identical full time histories, so **actual BDF time refinement
remains unverified**. Qualification is not a claim of whole-star stellar
structure or true convection; the original numerical source-table 0.1%
derivative requirement, full isotope/weak network, actual envelope, and
matched MESA26.4.1 1/3M tracks remain unresolved. A subsequent truly
binding predeclared step-refinement control is separately required.

## Reproduce

Run `scripts/verify_native_two_cell_predictor.py --new … --old … --profile …
--driver … --author-archive … --author … --mass … --baseline … --semineg …
--report …` using the exact authenticated external inputs from previous
experiments, with the exact original negative and semianalytic negative
instrumented reports; no source or compiled binary is bundled. Source and
installed case verification are independent; prior reports are used only
for source metadata, verification states, and later numerical comparison,
not to seed/infer actual trajectory or physical pressure.

Actual source and independently installed complete reports are byte-identical
SHA256 `6aab54a5f0dcf8f28802c6292e232e407d8a7bee977fe5b72b2dcff8d2c7df4b`.
Full installed suite **260/260 passed**, including four new offline exact
native-root surrogate, deterministic initial seed, whole-RHS and invalid
seed/default-start controls. This qualifies the bounded predictor independent
Radau method-control, not actual BDF refinement or M3 stellar acceptance.
