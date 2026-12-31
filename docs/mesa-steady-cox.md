# Frozen conditional steady Cox transport across the archived envelope

After reviewed mass/energy observability PR. Authenticate original 776-face
report, source EOS/opacity records and exact current r26.4.1 MLT source;
old r24.08.1 face weighting/default controls are separately pinned. This
is a conditional current Cox / TDC fallback mathematical comparison, not
historical TDC, actual old runtime configuration, or an evolving model.
The actual archived temperatures, radii, masses, L, compositions, and
mixing lengths are inputs; archived gradT, convective/radiative flux, conv
velocity, mixing diffusion, and labels are comparison fields only.

Old defaults alpha=2, Schwarzschild, alternate scale height on, nearly
unbounded velocity limiter; actual inlist and prior TDC state unknown.
Set those defaults explicitly as conditional, not inferred. All 776
interior face IDs frozen, include all actual labels and rejections. For
unstable Cox input require finite positive independent source center
thermodynamics, actual prescribed Λ>0, source τ_ml=κ_effective ρ_face Λ≥10
(Cox explicitly assumes optically thick; effective opacity is a
conservative lower bound to photon optical depth when conductive
transport reduces κ). Keep any thin face rejected; no extrapolation.
Stable radiative branch does not require convection-specific derivatives.
Source independent outer 560 EOS records contain χρ, χT, Cv; source
center Cp=Cv+P χT²/(ρ T χρ). Weight source Cp, χρ, χT, and actual density
using exact old face formula (inner k weighted by outer zone dm divided
by sum). Use independent face P,T,κ,∇ad,∇rad from prior qualified #83,
g=GM_face/r_face². No archive gradT target enters model or domain filter.

Current Cox mathematical equations source MLT (a0=9/4, Q=χT/χρ):

```
Kc = Cp g Λ² ρ sqrt(Q ρ/(2P))/9
Kr = (4/3) a c T³/(κ ρ)
A = Kc/Kr
δ = A²(∇rad−∇ad)
a0 Γ³ + Γ² + Γ = δ
Zeta = a0 Γ³/δ
∇T = ∇ad + (∇rad−∇ad)(Γ²+Γ)/δ
v = 2 sqrt(Q P/(8ρ)) Γ/A
D = v Λ/3
Lconv/L = Zeta(∇rad−∇ad)/∇rad
Lrad/L = ∇T/∇rad
```

Steady candidate normalized safeguarded root versus independent
high-precision Decimal Cardano for positive δ; scaled cubic residual
≤1e−12, relative Γ and total gradient parity ≤1e−10; also compare stable
physical gradient against source original Zeta expression, component
flux closure and independent flux ratio ≤1e−10. Exact stable branch
∇rad≤∇ad: Γ not physically applicable, ∇T=∇rad, v=D=0, Lconv=0. Tiny and
large cubic synthetic controls, radiative branch and convective identity
before actual; not claiming exact old Fortran/Cardano rounding parity.

Conditional archive comparison criteria frozen before outputs: candidate
mix type vs archived, total gradient rel ≤1e−3, signed component flux
fractions absolute ≤1e−3 and separate relative for components≥1e−3 total;
velocity and mlt diffusion positive-to-positive rel ≤1e−2, zeros explicit
(no tiny floor). Archive zero diffusion sentinel only explicit log≤−98
and velocity=0; otherwise retain numeric. Keep superadiabatic signed
and relative differences diagnostic separately, plus prescribed Λ/
[2 min(P/(gρ),sqrt(P/G)/ρ)] and source-conditional velocity limiter.
Record source low-T flags, thick/thin and missing derivative rejection,
all admitted results, all source internal parity and all archive gate
failures. If archived labels disagree with computed stability, retain.
Overall conditional archive comparison false if any reject or failed
gate; no full physical acceptance even if all agree. No change to
actual energy/geometry gates, no production route, no M3 issue closure.
Historical TDC and energy equation require unlogged prior states and
actual inlist. No fitting α or Λ, no default model, no M4 implementation.

## Actual conditional comparison (negative overall)

Frozen actual source report SHA256
`c05f4719d031aa460daf713d9e62ed011aa832565f9f886585957dcd195422d0`.
All 776 interior source stability labels match archived mix labels exactly:
518 convective, 258 radiative. Two unstable faces reject by the frozen
optically thick domain: zone 15 τ=8.286097953011563 and zone 16
τ=9.696099301959487. No domain relaxation. 774 admitted, of which 258 stable
and 516 unstable. **695/776 overall qualify**: all 258 stable, 437 of the
516 admitted convective. All 774 admitted satisfy archived label,
temperature-gradient, flux and diffusion tolerances; 763 meet velocity.
Among convective admitted faces the source total gradient signed relative
error is −5.0229e−5 to +4.4570e−5; convective flux fraction difference
−8.8074e−6 to +5.7252e−6; diffusion relative −1.21175e−4 to +4.06783e−5;
velocity relative −0.16215163186614123 to +0.006657491688784711, with
11 faces failing 1%. Superadiabatic diagnostic absolute difference
−1.38497e−5 to +8.79183e−6, relative −8.43185e−5 to +5.16056e−5.
Prescribed Λ over conditional old-default 2 min(Hp,alternate) spans
0.9999999965580143 to 1.0000000046709896, not fitted. Stable source overall
gradient relative error −1.42792e−7 to +5.76401e−7; zero convective
velocity/diffusion/flux exactly consistent.

The source numerical cubic root control is excellent: scaled polynomial
residual max 1.15463e−14, independent high-precision Cardano relative
max 3.99680e−15, cancellation-stable total-gradient comparison
max 4.21885e−15, flux-partition/ratio max 1.04361e−14. Nevertheless 68
admitted unstable faces fail the separately frozen independent explicit
source Zeta gradient comparison: max 8.16816836390899e−10 exceeds 1e−10.
Do not replace that negative with the stable-algebra pass. Candidate
qualification remains false; 706/774 admitted satisfy all internal
controls. The likely cancellation in `(1−Zeta)*gradr` is a hypothesis
for a subsequent observation-only numerical localization, not a changed
gate. The discrepancy between independently predicted diffusion vs
archived `mlt_D`, and predicted velocity vs archived `conv_vel`, also
requires source-label distinction; no inference of actual historical TDC
or unlogged mixing state. No full energy/transport closure, new default,
M3 issue closure, or new native route. Eight offline synthetic tests
passed, including δ from 1e−120 to 1e250 and explicit rejected thin face.
