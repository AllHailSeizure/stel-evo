# Fixed baryonic mass and experimental hydrogen evolution

The M2 solver fixes radius and composition. The new reference solver in
`stel_evo.mass_structure` instead fixes baryonic mass M and the finite
matching surface pressure; it solves for radius at the boundary. Put
x=(m/M)^(1/3), R0=(3M/(4*pi*rho0))^(1/3), r=R0*x*z and
L=M*epsilon0*x^3*h. The regularized equations are

- d(log z)/dx = (1/(rho/rho0*z^3)-1)/x
- dh/dx = 3*(epsilon/epsilon0-h)/x
- d(log P)/dx = -3G M^2*x/(4*pi R0^4 z^4 P)
- d(log T)/dx = min(nabla_rad,0.4)*d(log P)/dx

where nabla_rad uses L/m and local opacity. At the central cutoff, z^3 =
rho0/rho and h = epsilon/epsilon0; the physical outputs put r=m=L=0
exactly at the center. Supply either fixed finite matching temperature or
a grey Rosseland depth; the matching temperature is not the effective
temperature. The gas-only fully ionized EOS uses the actual isotope ion+
electron count when given Abundances. Signed net heat is supported, but
negative enclosed luminosity is outside this reference solver's supported
transport regime. No degeneracy EOS/atmosphere extension is claimed. The original gas-only default is unchanged; the explicit optional LTE gas+radiation reference is detailed in [hot microphysics](hot-microphysics.md).

The experimental `stel_evo.evolution` driver advances uniform Lagrangian
mass shells. It iterates isotope-resolved stiff burning, instantaneous
Schwarzschild mixing of contiguous convective shells, and hydrostatic
structure. The interpolation of shell-center compositions has exact global
mass-weighted integral for uniform mass cells (constant extension at the
endpoints); it is not a higher-order conservative local reconstruction.
At each step the net luminosity source is the time-averaged deposited
reaction heat minus the thermal and compression energy terms. Specifically,
u=1.5 P/rho for the gas-only default (no rest mass); with gas+radiation, use u=(1.5 P_g+3 P_r)/rho. v=1/rho and

  epsilon_net = epsilon_heat - (u_new-u_old + (P_new+P_old)/2*(v_new-v_old))/dt.

Escaping reaction neutrinos are already removed from epsilon_heat. Thermal
neutrino cooling is not implemented. Structure uses the step-averaged source
and implicit new thermodynamic state. Full-code independent first law:
integrate changes in thermal and gravitational binding energy, `-Gm/r` per
unit mass, plus finite outer-pressure work P_s*dV_s; compare with gross
reaction Q minus escaping reaction neutrinos and emitted luminosity. Reject
cumulative step residual above 1% and reject changes above 0.01 absolute
isotope mass fraction, 2% structure, or non-quasi-static duration; the
adaptive driver can retry a smaller step from the identical accepted state.
The event is central reconstructed H mass fraction <=1e-4, not a fixed age.
Checkpoints are JSON (schema 3 records the EOS and optional pinned Be7 source; schema 2 records only EOS; legacy schema 1 is gas-only), bound to a caller-supplied frozen configuration ID and
rate-source hash; callables are not deserialized, so the caller must supply
the same boundary/scales/opacity law and screening to resume. Outputs
distinguish failed attempts from accepted steps and preserve shell heat
and isotope diagnostics.

Smooth old hydrostatic profiles are interpolated by shape-preserving cubic interpolation in x; avoid piecewise-linear interpolation truncation amplified by 1/dt in the gravothermal source. Both the old linear control and the refined interpolation results are recorded on #16.

The exact n=5 static mass BVP is cross-checked against M2 and a manufactured
n=1.5 hot truncated star is used for numerical evolution controls. The latter
has the deliberately large constant opacity 1e4 cm^2/g to enforce efficient
convection and finite-pressure surface at T>10 MK; this is **not** a realistic
photospheric boundary or a benchmark at 1 or 3 solar masses. The candidate
rate domain is strictly 5–40 MK and 1–200 g/cm^3, including the whole profile;
unsupported outer layers fail rather than have their burning silently set
to zero. Real weak plasma rates and EOS/opacity, mixing and cooler-layer
coverage, omitted-channel contributions and matched MESA models remain
open scientific gates. No full main-sequence track, helium ignition or
observational claim follows from these tests.
