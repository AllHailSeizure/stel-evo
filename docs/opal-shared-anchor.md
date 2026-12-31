# Shared-anchor OPAL potential research

The [cell diagnostic](opal-helmholtz-reference.md) found that interpolating
pressure and integrating a local potential greatly improve source-node
agreement, but independent local thermal anchors cause energy and derivative
jumps. This increment investigates internal continuity and accuracy on
complete fixed-composition rectangles, not a production EOS.

Let `x=ln(rho/rho0)`, `y=ln(T/T0)`, and
`q=P/(rho*T)`. A tensor-product not-a-knot cubic spline interpolates q
across a rectangular set of exact source nodes, with no extrapolation. Write
`I(x,y)=integral_0^x q(a,y) da`. The numerical implementation integrates
the first spline exactly with its piecewise polynomial antiderivative;
the order of the two linear spline operators is immaterial. Its first
and second derivatives are continuous at internal knots.

At the lowest density the thermal anchor is a cubic spline of tabulated
`Cv` in y, with one source energy and entropy reference at `T0`.
Integrate `dU0=Cv*dT`, `dS0=Cv*dy`. The first integral is
computed with piecewise adaptive quadrature; the second by polynomial
antiderivative. The one potential and its consequences are

```
F = U0(T) - T*S0(T) + T*I
P = rho*T*q
u = U0(T) - T*I_y
s = S0(T) - I - I_y
Cv = Cv0(T) - I_y - I_yy
chi_rho = 1 + q_x/q
chi_T = 1 + q_y/q
```

The pressure and energy relationships and the Maxwell identity now come
from a single smooth potential throughout each patch rather than independent
cell offsets. The gas state must be finite and locally stable; the optional
analytic LTE photon correction is included once, and cannot rescue unstable
gas. Stability on sampled points is not a continuous-domain proof. There is
no pressure inversion, patch stitching, composition interpolation, or
evolution integration. The composition-specific source energy zero is
retained. A shared anchor within one patch is not a shared anchor across
different chemical mixtures.

## Source-node test

Authenticate the same OPAL Z=.02 member as the raw audit. Restrict the
source to density 1e-10–200 g/cm³ and temperatures 4,000–40,000,000 K.
For the repeated diagnostic, use two complete rectangles for every source
X: all 99 consecutive density blocks with their common temperature nodes,
and the lowest 50 density blocks with their larger common temperature
range. An exploratory calculation also included the lowest 30 density
blocks; these were not a blind physical validation set. In each audited rectangle every second node on both axes (even/even) is
the construction set; odd/odd interior nodes are withheld from fitting
and evaluated only if within the construction bounds. This is a source
interpolation holdout, **not independent physics, not an evolving model,
and not the 3-solar-mass held-out trajectory**.

Three offline manufactured tests independently check a bivariate cubic
pressure field, nonconstant Cv anchor (in physical T), Maxwell and
first-law identities across actual spline knots, photons, malformed
source rectangles, other compositions and instability rejection.
The external audit also compares finite differences crossing internal
spline knots against the analytic derivatives.

| Diagnostic | Hot complete rectangle | Cool lower-density rectangle |
| --- | ---: | ---: |
| rho bounds, g/cm³ | 1e-10 – 177.8279 | 1e-10 – 9.9999997e-5 |
| T bounds, K | 2.5e6 – 4e7 | 4e3 – 4e7 |
| Held-out centers accepted / rejected | 3185 / 0 | 9960 / 0 |
| Pressure relative error, median / p95 / max | 1.926e-7 / 7.869e-6 / 8.306e-4 | 2.395e-6 / 7.516e-5 / 1.168e-3 |
| Cv relative error, median / p95 / max | 1.540e-5 / 3.003e-4 / 4.166e-3 | 3.109e-3 / 0.1182 / 1.344 |
| Gamma1 absolute error, p95 / max | 2.105e-4 / 0.005295 | 0.06272 / 1.691 |
| adiabatic gradient abs. error, p95 / max | 7.627e-5 / 0.001539 | 0.02514 / 0.3237 |
| Scaled energy error, max | 4.958e-4 | 0.03119 |
| Scaled entropy error, max | 0.001013 | 0.002568 |
| Internal-knot FD controls accepted / rejected | 180 / 0 | 628 / 2 |
| FD Maxwell residual max, h=1e-5 | 2.465e-9 | 4.720e-9 |
| FD Cv relative residual max, h=1e-5 | 4.467e-8 | 0.02326 |

The energy and entropy scales are the same as in the cell study:
max(abs(u_source), P_source/rho_source) and max(abs(s_source), Cv_source).
The temperature-normalized pressure interpolation has improved the hot
source agreement substantially. It is still a limited numerical check.

The cool rectangle is a strong negative control: the two unstable knot
states (or their FD perturbations) are X=0 at T=13,000 K with density
1.7782791e-6 and 1.778279e-5 g/cm³. At X=0, rho=1.778279e-7,
T=32,500 K the spline Cv is only 1.34255e6 erg/(g K) versus source
8.87715e7. The worst knot-crossing FD Cv residual decreases from 0.23245
at h=1e-4 to 0.023265, 0.0023267, 0.00023281 and 0.000023992 at
successively tenfold smaller steps. Thus the FD discrepancy converges
but the physical Cv error remains severe. A smooth potential is not
evidence of fidelity through the partial-ionization regime.

The hot result motivates further investigation of stable composition and
domain interpolation, rather than expanding the domain under weaker
acceptance. The cool result motivates an independently evaluated
composition-matched free-energy EOS (such as FreeEOS) instead of
forcing OPAL pressure splines through ionization zones. MESA itself uses
a [hierarchical blend of multiple EOS sources](https://docs.mesastar.org/en/26.4.1/eos/overview.html),
so these raw OPAL results cannot stand in for the independent MESA solver.

Run from the installed package:

```bash
python scripts/verify_opal_shared_anchor.py /path/to/EOS5_data_02z > shared-anchor-audit.json
```

Report SHA-256 (binary64 run; last digits may vary across platforms):
`2cf9e0202625125dbe4a2f07196a133a259e5e661d65bd9996340015b1f3d73f`.
Source SHA-256:
`3e4611f1482d97745ca19616c2be96bc940ab84e873fbb8eb96973e4e21c3eac`.

No source data distributed. None of these diagnostics close M3 acceptance
gates or authorize M4.
