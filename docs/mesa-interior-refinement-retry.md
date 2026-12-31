# Frozen feasibility-aware centered derivative retry (not independent model)

After #89 reviewed, require exact original BVP negative report and
observation-only localization proof, replay both byte-identically. Same
original 2262-cell tripled seed from the original qualified coarse archive
numerical solution, same source cache/domain, exact boundary mass/P/T,
composition, prescribed source heat, physical equations and conditional
stable Cox law, no new independent seed, no source expansion. Original
751 independent seed rejections and original refined failure at call6
remain immutable even if numerical retry qualifies. No actual M3 closure.

Only change the centered finite difference step. Start with original
Solver.steps including fixed q/t/lnV bounds and minimum floor1e−10. At
every valid base, take additional fixed cap fraction0.1 times minimum
incident positive log-pressure margin / |dlnP/dq| for q; for t use
both log-pressure margin / |dlnP/dt| and log-temperature margin / ln10.
Source derivatives dlnP/dq=ln10 χρ at fixed t; dlnP/dt=ln10(2χρ+χT)
at fixed q. Preserve original volume step. No lowering floor, no
one-sided derivative, clipping or fallback. Strict source and physical
± centered validity must hold; any invalid derivative rejects entire
solve. Fixed margins from current physical state, not archive fit or
changing source model. Keep original sparse six-color pattern, Newton
linear solve, damping 1..1/1024, accepted iteration cap30, residual
cap500 including independent audit calls, 1CPU and wall time20min.

At each Jacobian construction independently audit six fixed refined
columns (all six colors): q cell2 (even), q cell5 (odd), t cell6 (even,
original first pressure offender), t cell3 (odd, other central offending
face), lnV cell2 (even), lnV cell5 (odd). Indexing zero-based 2262 cells.
Individual uncolored centered ±h and ±h/2 at each selected column, strict
source/physical validity and h/2≥original1e−10 floor; compare colored
full residual derivative vector vs uncolored h and uncolored h/2, maximum
scaled absolute difference with each denominator max(1, |reference|)
≤1e−3. This includes entries outside proposed sparse mask. If any parity
fails or derivative state inadmissible, stop; count all audit residual
evaluations within unchanged cap500. No retry/audit omission. Synthetic
nonlinear local-dependency parity with fixed steps and deliberate
invalid-trial/floor rejection before actual. Verify original tripled base
residual history exactly unchanged. Use same independent final source and
physical audit from prior BVP, residual ≤1e−7, source and other original
strict gates; compare common original cell and face R/P/T/ρ/L against
original coarse conditional result, mesh ≤1e−3, separate archive proximity
not solver objective. Only conditional archive-initialized mesh control
could pass, not independently initialized actual star; keep overall full
scientific acceptance false regardless. If fail, report exact reason,
iterations, source and audit outcomes without changing thresholds or
restarting. No M4 or default changes.

## Actual mirror retry: physical refinement qualifies, spatial gate still false

Original BVP and localization both replay byte-identically. Source retry
report SHA256 `c55ab5a17a5c3914d3b29aa5789fa223357385cad4055029318d5c1c09b6afc2`.
Same 2262-cell seed max residual0.7185012287477959, L2=4.385911367571396.
Three full Newton steps accepted, 112 residual evaluations including all
36 derivative evaluations per iteration. No rejected line-search trial.
Step1 max0.007502225918752331, step2 3.567126577976686e−7, step3
2.419400923030101e−9. Fixed six-column colored versus uncolored derivative
exact equal in all eighteen comparisons; maximum scaled h/2 parity per
iteration4.8790032071709795e−8, 2.048114176511407e−8,
1.4577517175053407e−8, below frozen1e−3. Original floor retained, no
one-sided derivative. Step counts reduced q/t14/27,12/18,12/18 by analytic
cap only, logV unchanged. Source and all physical trial constraints hold.

Independent final source/physical audit qualifies: maximum physical
residual2.41314052823851e−9, residual parity1.5070983693142159e−9,
independent source field parity1.6562307081358085e−12, source
thermodynamic max7.3072139664343e−5; cubic/flux maximum1.3988810e−14/
1.2656542e−14. Boundary P/T relative −1.6653e−15/−4.4409e−16,
source prescribed heat/L and mass sums exact same as coarse. No changed
boundary or physical source. Actual finite boundary radius6.654507567333623e10
cm, 1526 convective faces of2262. Separate archive proximity diagnostic
max0.402430% (P at zone776), still under1%; not solver target or independent
model evidence.

**Original spatial comparison fails frozen1e−3.** Coarse754 versus
tripled2262 common-coordinate maxima: P0.002984097952302256 (zone776),
T0.0011869001288800085 (zone532), ρ0.002484148166183031 (zone408),
R0.0006914278543315167 (zone776), L2.220446049250313e−16. Thus P,T,ρ
fail; R,L pass. Both numerical physical static solutions qualify, but
conditional archive mesh gate remains false. Original independent
n=1.5 seed751 rejections and original derivative trial6 fine failure
remain immutable, overall `qualified=false`. A separately frozen third
mesh can test 3→9 convergence without changing the earlier 1→3 failure;
no claim of achieved independent initial model, full star/evolution or
M3 completion. Two synthetic controls passed. No source extrapolation,
changes to physical laws, acceptance threshold, boundary or prescribed
heat, no new default route.
