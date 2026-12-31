# Semianalytic Jacobian for the bounded native two-cell Radau control

Follow-up to [the original failed two-cell method control](native-mixed-two-cell.md).
Research evidence for #14/#16/#17/#18, not convection, whole-star physics,
full nuclear network, screened or independently verified weak-rate model,
or MESA matched evolution. Original numerical source composition derivative
0.1% gate remains false. This explicit native physical mixture path does not
replace that distinct source or any M3 gate.

Original uninstrumented two-cell cap-negative report SHA256
`6a6a8815690212be6e81a910f05c4550a7b98d29ff112866b3ae92152d2cc703`;
complete instrumented report SHA256
`3733802a47aac3773f7b49e1c006d4cfa5ae36cfff4da1c431e8438c3424a0a8`.
Original coupled Radau failed in ODE integration at maximum RHS trial
τ=.573815475, 5,000 native calls, before accepted endpoint or independent
quadratures. Both coupled BDF controls passed their component ledgers but
have exactly identical accepted-step history, max actual Δτ=.02184545
(both prescribed maximum step limits inactive); not true refinement. The
purpose here is to test whether an independently checked local Jacobian
makes the originally failed Radau feasible under **the identical cap and
all unchanged physical and assessment constraints**. Do not increase budget,
remove required auditing or change initial state to secure a pass.

## Semianalytic construction; numerical source derivatives remain explicit

Original manufactured equal-baryonic-mass two-cell model frozen exactly:
zone764 source, symmetric H↔He and T offsets, physical independently
computed common Pext, exact source native FreeEOS supported mixture with
neutral H2 correction by H nuclei, candidate bare pp/pD/He3He3 + separate
ν, explicit antisymmetric molar/enthalpy mixing operator. Same original
isobaric inversion constraints, source bounds, Newton tolerance/damping,
source cap and solver times. No native EOS approximation introduced.

Each local scaled state has logD, He3 change, He4 change, enthalpy change,
and three diagnostic nuclear extents. Differentiating exact baryon
coordinate construction gives `∂Y_D/∂logD=Y_D`, `∂Y_3/∂z3=Y_SCALE`,
`∂Y_4/∂z4=Y_SCALE`, and proton derivatives from `A·dY=0`; all other
species remain fixed. Diagnostic reaction extent columns have **exact zero**
RHS derivative (they are integrated ledgers, not independent state controls).
Native thermodynamic pressure/enthalpy implicit Jacobian uses analytic
source χρ,χT,Cv and ∂E/∂lnρ, as in the preceding isobaric control.
At fixed baryonic ρ/T and changed physical isotope composition, only
native **composition partials** of lnP and neutral E use centered finite
differences in the three local scaled composition directions; H-target
derivative is analytic. The source EOS does not supply all isotope
composition derivatives, hence the result is **semianalytic**, not a
claim of analytic exact native EOS derivatives. For each state solve
`(∂F/∂lnρ,lnT) d(lnρ,lnT)/dz = −∂F/∂z` where F is exactly the original
pressure/enthalpy residual. At fixed H variable, H2 gauge and changing
atomic-mass normalization are included in these native fixed-state
partials (not numerically frozen).

Analytic scalar original stored REACLIB `dln k/dlnT` by derivative of the
sum of exponentials; for example `df_pp=f_pp[dlnρ+(dlnk_pp/dlnT)dlnT+2dp/p]`,
`df_pD=f_pD[dlnρ+(dlnk_pD/dlnT)dlnT+dp/p+dY_D/Y_D]`. Other local kinetic
flux derivative, linear molar/enthalpy exchange, logarithmic D quotient
(including stiff local and cross-cell exchange derivatives), H rate and
extent rate derivatives follow these exact chain rules. Native composition
partials can be unresolved below machine precision for tiny D, so quantify
step agreement and independently challenge the **whole RHS**, including
logD stiffness, small non-stiff rows/columns and exchange blocks; never
claim numerical source differences that have not resolved.

## Frozen independent Jacobian gates before any candidate integration

Four frozen comparisons: initial state burn+mix; analytic pure exchange
midpoint τ=.5 with pure mixing RHS; exact same midpoint with burn+mix RHS;
previous qualified BDF endpoint with burn+mix RHS. Last is only a verification
state, never a new starting solution or fitting target. Source initial
metadata equality verified against exact prior result. Numerical parity
experiment uses a **separate** native source evaluator/cache and its own
5,000-call cap; cache is never shared with the candidate. Every source
state satisfies unchanged bounds, original source versions authenticated.

Fixed composition FD h=1e−3 and 5e−4 scaled coordinate; candidate always
uses fixed 5e−4, not selection by verification result. Native partial
step comparison ≤1e−3 relative with 1e−12 derivative scale floor. Whole
independent source RHS central differences h=1e−3/5e−4 on **all 14**
coordinates including unused extents. Semianalytic vs fine whole-RHS FD
and independent FD step comparisons must each agree ≤1e−4 max row-scaled,
non-logD-column-scaled and logD row-scaled (denominator floor1e−8). Separate
cross-cell logD exchange derivative agreement ≤1e−3 relative, exact zero
unused extent columns; analytic rate slopes vs independent scalar
log-temperature centered FD h=1e−5 ≤1e−7. If any parity fails, skip the
candidate solve, record the exact failure. No tuning of source or
verification states, FD steps, derivative thresholds or source domains.

Only if all pass, rerun **original coupled Radau** with explicitly supplied
semianalytic Jacobian (baseline solver calls unchanged by optional callback
injection; no default mechanism or fallback). Same initial state, RTOL1e−9,
ATOL1e−11, maximum scaled-time step .125, original native evaluation cap5000,
all accepted-state physical gates, required independent Simpson 65/129
flux and exchange integrals, native-pressure work quadrature and independent
nested endpoint/Cp audits. Candidate independent comparison to previously
qualified fine BDF endpoint ≤1e−4 if completed. Even a completed new method
control would not retroactively prove original BDF refinement or erase the
original capped failure.

## Actual results: parity passes, independent bounded method still fails

All four native source parity controls qualified within the separate 383
native-call budget, no cache sharing. Actual maxima across the controls:

| Independent derivative check | Maximum | Gate |
| --- | ---: | --- |
| Native composition partial h/2 refinement | 3.0780e−8 | pass |
| Semianalytic vs whole FD max row-scaled | 4.1667e−8 | pass |
| Non-stiff column-scaled parity | 4.1667e−8 | pass |
| logD stiff row parity | 4.1667e−8 | pass |
| Independent whole FD step refinement | 1.2501e−7 | pass |
| Separate cross-cell logD exchange parity | 4.3449e−8 | pass |
| Scalar analytic rate slope vs independent FD | 5.5985e−11 | pass |
| Unused diagnostic extent columns | exact zero | pass |

Accordingly, candidate semianalytic Jacobian Radau was executed under the
same frozen controls. It **reached accepted τ=1.0**, unlike original
incomplete ODE, and accepted-state audit completed within 4,686 native
calls. 750 RHS calls, 2 supplied Jacobian builds (24 new native source
state calls for composition partials). Maximum accepted Δτ=.01425929;
accepted history SHA256
`0c129533aaab452b33cd1f88adb8dccb1beb1668923de3272202abc47f582b2f`.
But the required first independent 65-point flux/exchange/work quadrature
hit **the exact same frozen total 5,000 native call cap**, before finishing
either quadrature, independent endpoint or full BDF comparison. Stage
`quadrature65`, not ODE integration. Original numerical negative preserved.
No reduction of quadrature points or endpoint checks, no cap modification,
no new physical model to get artificial completion. The new accepted
partial ODE result is useful but **not independent method qualification**.
Initial new study report SHA256
`71ddf02ceecd69801045785a1073a004ada372360c5db6a77ff4e00ce742fafe`;
subsequent observational-only partial ledger recording preserves all
original numeric fields/gate values and still reports false.

The observational-only partial accepted-state metadata reproduction gives
106 accepted steps and accepted τ=1.0, strictly monotone nonnegative extents,
baryon ≤4.441e−16, global charge ≤3.159e−16, global species≤7.954e−17,
scaled global energy≤4.968e−9, enthalpy≤4.677e−11, neutral rest≤5.786e−8,
pressure≤1.422e−14 and source enthalpy≤9.754e−14. Partial candidate final
T14,732,440.38707754 and14,728,445.866141202 K, baryonic density
117.76318498912552 and117.79749298885089. Accepted energy and molar ledgers
are retained as explicitly **partial** observations from the completed ODE
and accepted-state audit; they do not qualify the uncompleted independent
quadrature/endpoint or method comparison. Removing new partial metadata
reproduces every original numerical value and gate exactly; instrumented
source SHA256 `24b5b0936941daf0217e06ad7bb24e55624051983e6fcaf6e353829b178aa456`.
No source or solver tuning. This is a clear improvement in computational
feasibility over the original Radau capped at τ=.5738, not a pass of the
full bounded independent-method protocol. Preserve the original BDF
identical histories and both original and new Radau negatives, and
investigate further deterministic numerical efficiency only under the same
physical constraints and required validation budget.

Run `scripts/verify_native_two_cell_jacobian.py --new … --old … --profile …
--driver … --author-archive … --author … --mass … --baseline … --report …`.
All input files external and exact authenticated as before; no author
source/binary or profile distributed. Whole-source Jacobian validation and
candidate use separate native evaluators and caches. Baseline `solve_control`
adds no callback by default and the original research result/constraints
remain unchanged. No production solver or default coupling.

Source and independently installed complete partial-instrumented reports
byte-identical SHA256
`24b5b0936941daf0217e06ad7bb24e55624051983e6fcaf6e353829b178aa456`.
All **256/256 installed tests** passed, eight new offline analytic/fake-EOS
whole-RHS and rate-slope/unused-column/callback checks. Passing software
verification and all independent Jacobian parity checks do not turn the
bounded Radau method-control false gate into a pass.
