# Manufactured reduced pp-I hydrostatic expansion

Frozen before any actual native heating execution. Applies only to the
previous qualified self-gravitating, pressure-confined 0.001-Msun weak
Newtonian baryonic-mass sphere, original fixed boundary Pext, exact physical
native FreeEOS source and local/source domain. Authenticate prior static
result SHA256 `5675a75ccd75855499a1435e60d966211745b8e30063d3c15e94d2b37fdb0235`.
Each case independently recomputes its static seed at 3,6,12 equal-mass
shells, so no reuse of a trajectory as an input. Same source composition
and initial D seed. No radiative/convection/transport, mixing, full source
network, screening, verified weak losses or actual star.

Hold mass and external pressure fixed for 1e11 s. Quasistatic at every
accepted time (not a hydrodynamic trajectory). Solve each shell's native
P(rho,T,Y)=Pext+∂Ω/∂V_j simultaneously with

```
u_j(new)-u_j(old) + W_j/m_j = Δξ · (Q − candidate ν)
W_j = ΔV_j ∫_0^1 (Pext+∂Ω/∂V_j(Vold+x ΔV)) dx
```

with the original neutral atomic rest/thermal energy convention. Volume-path
work is explicitly the straight segment of accepted old/new shell volumes;
it is accounted exactly in total because ∂Ω/∂V is a gradient. Positive W is
work done by expanding material. Candidate 8-point and independent 16-point
Gauss–Legendre integrals use independent closed-form and quadrature
self-gravity, respectively. Require per-shell independent work relative and
exact ΣW = Pext ΔVtotal + ΔΩ relative ≤1e-7. Nuclear heat, thermal change,
external work and gravity-energy change are kept separate, no double-count.

Only bare pp, pD, He3He3, original AME Q and candidate neutrino. For each
step, unknown positive pp and He3He3 integrated extents, positive D and
native logρ/logT; Δξ_pD = Δξ_pp + YDold − YDnew, all positive. Neutral atomic
mass change separately verifies Q. No algebraic equilibrium substitution.
BE integrates pp and He3He3 at endpoint and uses exact implicit linear-D
update `(Dold + dt*fpp)/(1+dt*lambda)` (lambda=rho*k_pd*Yp). Independent
exponentially fitted midpoint (EM) integrates pp and He3He3 at logarithmic
rho/T midpoint and arithmetic composition midpoint, D solves exact
constant-midpoint-coefficient dynamics
`Dold exp(-lambda dt) + (fpp/lambda)(1-exp(-lambda dt))`. Direct independent
integrated pD equation `dt*lambda*Dnew` for BE and
`dt*fpp + (Dold-fpp/lambda)*(1-exp(-lambda dt))` for EM; both check actual
D and all extents without relying on the same algebraic balance. Subnormal
exp underflow is physically the exactly negligible decaying transient, not
forcing the equilibrium state in transitions. Atomic source point inversion
and independent final native source batch/physical rate evaluation are
required. Fixed supported spectators and other isotope inventory exact.

Cases frozen before native results: BE 3 shells×4/8/16 steps; BE 6/12
shells×8 steps; EM 3 shells×8/16 steps. Same 5000 total native evaluation
budget per case including fresh static qualification, all source points and
endpoint direct batch. Each step independent nonlinearity initialized from
previous accepted state and local bare-rate scales, not reference results;
use scaled logρ/T change in expected per-step heat over old specific u, log
positive pp/He3He3 extents relative to old rate×dt, and logD ratio. HYBR
root xtol2e-9, finite-difference eps1e-10, max1000 evaluations. Initial T
scaled guess .5, no density/composition perturbation. Strict source guards,
no nonconverged approximation acceptance, no step cap/domain relaxation.

Pressure, relative gravity virial, baryonic shell mass ≤1e-8; independent
analytic/quadrature gravity ≤1e-7. Rest mass/thermal per-shell and global
ledger ≤1e-6 relative to heat/release, reaction-extent/D check ≤1e-6;
absolute baryon/charge/stoichiometric conservation ≤1e-12. Final independent
native batch and stored-rate parity ≤1e-12. Work gates ≤1e-7 as above.
Signed changes compared using max(|a|,|b|,floor), not absolute total
thermodynamic scales: heat/gross/ν/internal change/external work floor
1e-10 times initial total thermal energy, gravity ΔΩ 1e-12×GM²/R0,
normalized volume change1e-12, normalized radius change1e-10, mean ΔT/Δρ
floor1e-10×base T/ρ; abundance changes and extents1e-12 in molar units,
D abundance change and endpoint1e-30. Require fine BE, EM and cross-method
comparisons ≤1e-4 and BE 4→8→16 aggregate differences shrink for the same
physical quantities as the spatial test. Require 3→6→12 differences shrink for global heat,
Δu, ΔΩ, external work, radius and mean temperature changes, fine-middle
≤1e-3. Native source/model/energy gates remain unchanged; preserve failures.

Offline tests (no actual source outcomes): stiff positive D limit and
short-step continuity; exact stoichiometry/baryon/charge/D; independent
8/16-node forward/reverse shell work and total gravity ledger on nonuniform
3/6/12 shells; full synthetic ideal-gas fixed-entropy sphere coupled step
for each BE and EM, independent gravity/energy ledger, actual expansion.
Nine offline tests pass. Actual source calculation gated on reviewed static
PR merge.

## Actual frozen result: overall FAILED

Final pre-native script SHA256
`e7324b264d6cff1b5a36d1be31f1f84cf862c052f1a63b1ac074cfaedae8b292`,
protocol SHA256
`eb734ff1689cebea3fec33b4fec87d767452296634f629e59637a840d2a4a102`.
Original uninstrumented source report SHA256
`3f3b7beb5f5523272874b6504bfa0852a125c2da2bd4a1762dc70e2cc0f0186a`.
**Five of seven cases complete, both fine time-refinement solves reject,
so overall qualification is false.** Preserve failed strict HYBR status
(“iteration is not making good progress … last ten iterations”); no residual-only
acceptance, method switch, gate relaxation or retuning.

| method | shells | steps | result | native calls | accepted completed steps |
|---|---:|---:|---|---:|---:|
| BE |3|4|qualified individual|304|4|
| BE |3|8|qualified individual|355|8|
| BE |3|16|rejected HYBR|491|7|
| BE |6|8|qualified individual|708|8|
| BE |12|8|qualified individual|1386|8|
| EM |3|8|qualified individual|376|8|
| EM |3|16|rejected HYBR|364|2|

No completed fine endpoint for BE16 or EM16. All accepted prior states
pass source/domain, independent pressure/virial/mass, work, rate/extent and
rest/charge/baryon gates. Completed 12×8 case: ΔT mean +4115.7403 K,
ΔR/R0=9.1989374e-5, nuclear heat 2.28931669e42 erg, neutral internal change
1.375768085e42 erg, external Pext work9.041698091e41 erg, ΔΩ9.378795589e39
erg. Global final first law 9.9443e-13; independent accepted per-shell
thermal balance5.947e-11, global per-step balance1.303e-11, independent
work radius/path sum5.957e-13, hydrostatic virial1.501e-13. Across completed
five cases final energy errors ≤5.667e-12 and gravity-work ≤4.277e-14;
endpoint native ≤7.051e-15 and rest ≤2.187e-10.

Post-hoc compare *only completed cases*, separate from the failed global
qualification. Original report correctly leaves full comparisons empty:
BE 3-shell 4→8 heat error3.480e-4, He3/other species change max2.178e-3;
same 8-step BE/EM heat3.492e-4 and species4.098e-3. Both exceed the final
1e-4 target, though not the predeclared fine comparisons. Actual 8-step
BE spatial coarse/fine aggregate differences shrink: 3→6 then6→12 heat
5.283e-5→1.438e-5, ΔΩ .0020546→.00056024, radius4.869e-5→1.325e-5,
mean ΔT4.205e-5→1.144e-5. The spatial control on that one fixed time grid
is genuinely useful partial evidence, not a complete time/mesh/method pass.

### Observational failed-root instrumentation

A second execution added only data from the already-returned HYBR result;
no new native queries, alternative roots, tolerance or solver status changes.
All original report fields compared exactly equal after removing the two new
diagnostic fields. Both return status 5 and success false; retain rejection.

| failed case | attempted step | function evaluations | max returned scaled residual | max raw pressure residual dyn/cm² | max raw thermal residual erg/g | approximate Jacobian condition |
|---|---:|---:|---:|---:|---:|---:|
| BE 3×16 |8|47|7.819e-11|428.421|3.3853|12.594|
| EM 3×16 |3|49|9.789e-11|548.690|3.5912|27.683|

All three returned candidate states in each failure satisfy original local
and mapped atomic native support and already exist in exact source cache.
Returned extent residuals ≲2e-23 mol/g, logD residuals ≲2.5e-15. Returned
thermodynamic residuals are close to numerical precision of ~1e17 pressure
and ~1e15 energy states. Approximate QR Jacobian condition evidence does not
indicate a singular system. These observations support investigating a
separate mathematically equivalent robust nonlinear solver; they do not
qualify rejected steps or establish actual physical time refinement. The
instrumented source report SHA256 is
`a549a031950ad401ea90b9a27a2318eb257454cf3c87c6df7a327e37de627d63`.
