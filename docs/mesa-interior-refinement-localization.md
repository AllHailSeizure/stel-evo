# Frozen observation-only refinement failure localization

After exact reviewed #88, independently rerun original BVP and require
byte-identical report
`27c3088c9e5e0bfa29f38e108bea7d8c1777a3de94e77ca27eb083710f187abc`.
Keep independent n=1.5 seed751 rejects, qualified coarse archive
initialization, refined2262 centered-difference rejection at call6 and
all original gates. No new Newton solve or changed candidate perturbation.

Reconstruct exact originally qualified coarse state (q,t,lnV) from
immutable report and deterministic tripled seed from coarse numerical
solution and same fixed outer boundary; cache and proof hashes original.
Check regenerated refined base source domain, monotone V/P/T, max and
L2 physical residual match the exact original initial record. Compute
original centered-difference steps from `Solver.steps` byte-for-byte;
replay the 12 original field×parity plus/minus perturbations at the SAME
fixed base (including diagnostic controls after original first rejection,
not solver continuation). Identify every invalid adjacent volume, pressure
or temperature difference, exact field, cut cell/parent zone, base margin,
trial signed margin, actual perturbation/step, whether boundary involved,
source domain failures and first invalid evaluation. Repeat `physical_residual`
only as an observation on these original perturbations; no altered step,
no new line search, new source domains or solver retry. These calculations
are not an attempted new refinement and may not qualify the original one.

For a prospective feasibility-aware centered-step design only, calculate
linearized physical-margin bounds at this same fixed base (not executed).
For q derivative at fixed t, d ln P/dq = ln10 χρ; for t at fixed q,
d ln P/dt=ln10(2χρ+χT), d lnT/dt=ln10. Parent-independent physical
neighbor log-pressure and log-temperature margins including exact outer
boundary (no inner m=0 face). Report the `.1 × min(margins/sensitivity)`
cap on original h, counts below original and original minimum1e−10,
without testing capped steps or changing the previous solver. This is
only a diagnostic linearized margin, not proof of future feasibility;
separate root-approved protocol before any retry. Keep archive-only
coarse qualification and overall negative. No source expansion, fitting,
M3 closure or real evolutionary track claim. Synthetic positive monotone
and intentionally inadmissible perturbed-state controls, exact source
margin bound against analytic log differences.

## Actual fixed-base rejection localized (original negative unchanged)

Original #88 report replayed byte-identically. New observational report
SHA256 `e76d95a89cbf53850699902e6ad695235992f0abfa82797ddb615dad8f99b7ad`.
The exact tripled base is valid: maximum residual0.7185012287477959,
L2=4.385911367571396 unchanged, minimum signed log monotonic margins
pressure2.9072582048866157e−6, temperature3.1378243677147508e−6,
volume2.9948155884065054e−6. All twelve original fixed-base perturbations
observed; eight q/lnV trials valid, four t-color ± trials inadmissible;
no source-domain rejection. The exact original first invalid residual
call6 is t-even +1e−6 at fixed q, on refined cell6 (parent zone775) against
inner cell5 (parent zone776): pressure log margin +4.066077146177391e−6
becomes −2.876551923295296e−6. T and V margins remain positive. The
opposite-color t trials also invert one or two central pressure faces,
worst −4.03537120957131e−6 (cells2/3, zones777/776). Thus this is a
finite-difference trial's physical pressure ordering violation, not an
invalid base or evidence of physical nonmonotonicity in a solved refined
model. No new perturbation was executed.

Prospective independently derived linearized margin cap, fraction0.1,
would reduce the original step for 14 q and 27 t cells at fixed base.
Minima q1.2484287453512299e−7, t4.187546285028396e−8; unchanged logV
minimum2.9948111039507784e−8; none below original floor1e−10. These are
observational calculations of source analytic pressure sensitivity at
this point only, not evidence the modified perturbations are valid.
The subsequent separately approved mathematically equivalent derivative
retry must protect every original source and monotone state constraint,
retain identical seed/mesh/equations/heat/boundary/budget/floor and prior
failure, verify selected independent uncolored/h/2 Jacobian controls;
stop on any invalid derivative or failed parity. No one-sided fallback
or floor relaxation. No independent initialization, star, mesh convergence,
or M3 closure claimed here. One synthetic control passed.
