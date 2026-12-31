# Actual full archived 776-face geometric/source/transport consistency control

Frozen before actual face residuals. This is full archived 1-Msun r24.08.1
profile at 3.045 Gyr (file SHA256
`1a04ac50da99d9d6727ba75638a3433296dd2d841907cb4d32feecfeb7d6d52b`),
exact 777 center/zone IDs and all interior faces2–777
SHA256 `83a75ad76825c02e0900bc42503c2abdf0e46897b1503504e46391d9ec75b0d8`.
Actual input geometry strictly decreasing face mass/radius/mmid outward→inward,
archived velocity exactly zero, rotational geometry factors fp/ft exactly1,
259 radiative and 518 convective cells. Conditional Newtonian gravitational
mass approximated by logged face mass under these geometry conditions. No
unobserved configuration inferred. Actual mass is 0.9992858 Msun, initial
1 Msun (do not substitute the latter). Header old MESA Msun/Rsun/Lsun and
original cached G=cgs6.67430e-8, c=2.99792458e10 used. Source exact old
`star_utils`, `hydro_temperature`, `hydro_vars`, `micro`, constants,
`profile_getval` and defaults pinned by earlier source controls.

Authenticate exact original independently reconstructed numerical source cell
reports, inner 217 EOS `01e1141cfa89547188a489dd8e83e1ff9826514d91a0396245c0b0a18d961e43`,
inner 217 opacity `a52533da05fec83338fc9b238a57f3a7c95c66b0cfc89b34667b331c3761ae05`,
outer 560 EOS `075100de98a641eda63a86fc5d4dfc8c7145cc3b8ff90c659b97db5171408b29`,
outer 560 opacity candidate `bc20b9563d8c7e2feb6c9bee5027918963d87b0386837b17e3d345bdaed1b9eb`.
Use only independently admitted numeric source centers P,∇ad,Cv,κ;
inner source original formatted pad8 and outer original pad8. The 23 low-T/
blend cell source opacities remain conditional current-source preprocessing,
not exact old low-T implementation. Preserve corresponding face flags and
reject absent source center, no hidden extrapolation. Distinguish archive
baseline vs source-predicted centers (not exact physical isotope EOS, and
not independent new-star prediction).

## Geometry, signed source residuals, luminosity ledger

Cell mass = logged `10^logdq`×header actual stellar mass. Independent
face-difference and logged midpoint mass checks, stable shell volume
`4π/3 (rout-rin)(rout²+rout rin+rin²)`, core inner r=m=L=0. Check explicit
source volume/density consistency. Face-midpoint mass difference from
archive `mmid` separately compared to `0.5(dmouter+dminner)`; original source
uses weighted adjacent centers, do not confuse a center with outer face.
Hydrostatic `dP/dm=−G mface/(4π rface^4)` and independent adjacent-cell
finite difference using half total cell widths to avoid subtracting tiny
outer mid-mass differences. Old exact `get_face_weights`: interior cell at
face k weighted by outer adjacent cell width /(sum), the outer cell by
remaining weight. Source and archive separately weighted P,T,κ,∇ad.
Source thermal gradient from actual T difference and source pressure
difference using weighted T,P, not from assumed archive gradient.
Observed face ∇ad is `gradr−gradr_sub_grada` (logged center `grada` is not
face). Original old `get_gradr_face`:

```
Pradface = a Tface^4 / 3
∇rad = κface Pface Lface / (16π c G mface Pradface)
∇T = (ΔT/Tface)/(ΔP/Pface)
Lrad = Lface ∇T/∇rad; Lconv = Lface−Lrad
Lrad_direct = −(4πrface²)^2 c/κface · (4a Tface³/3)(ΔT/Δm)
```

Last independent radiative diffusion from actual geometry, temperature
finite difference and source opacity; it does not reuse the weighted
source pressure-gradient ratio. Compare each against logged face
`lum_rad`, `lum_conv` (old Lsun→erg/s) and `gradT`, `gradr`, actual face
∇ad, signed residuals. Flux differences normalized to total face L;
additionally report/gate separate relative component errors only when
|component|≥1e−3×|total L|; no normalization concealing tiny-component
failures (signed flux difference retained). No actual luminosity or
convection law is independently predicted: actual L, T and gradients
are independent archived input geometry/thermodynamic constraints. This
checks source component/face/diffusion consistency, not a solved BVP.
Raw actual archive face and geometry residual tolerance 1e−6, independent
source reconstructed face residual tolerance 1e−3, preserve every failure.
Record both raw and source qualification counts, conditional source faces,
actual midpoint difference errors and separate gate counts. Do not force
geometry closure by replacing archived L/P/gradients with derived values.

For every777 cell: signed actual Lout−Lin vs dm(eps_nuc+eps_grav−non_nuc_neu).
Record actual and prescribed source in erg/s, signed error, **unfloored**
local relative denominator max(|actual|,|source|), secondary display-only
floor 1e-12×Lsurf, global independent integrated prescribed energy vs
actual luminosity difference; local and global gates 1e-6. A floor cannot
promote a failed local balance. Weak heating/cancellation residual
failures previously observed in hot core must remain explicit; actual
cell source `eps_grav` prescribed, not predicted by this model. Header
Mstar, logdq, face mass, midpoint, volume, local energy and global sums
all separately retained.

Old archived default MLT=TDC, mixing_length_alpha=2, unknown actual inlist
and past convection states; do not assume Cox or steady TDC or fit inferred
parameter. If transport identity/control passes, separate conditional
physical convection law validation must be established before any
full-star BVP/evolution. No claim of actual matched MESA26.4.1 1/3-Msun
tracks, no default source route, no M3 issue closure. Offline tests
independent exact synthetic weighted face, hydrostatic/diffusion split,
and explicit weak-energy-floor case where local failure remains while global
passes. Two pass. Actual data analysis after reviewed opacity candidate.

## Actual result (negative overall qualification retained)

Source report SHA256 `896455e8577d03e5d9a1d4699fa536bf26e0acefbb15be73874575d17c05320e`.
All 776 raw archive and 776 independently reconstructed numerical source
faces meet their predeclared criteria, including 23 faces with conditional
low-temperature opacity source involvement. Raw hydrostatic signed residual
range −2.762e−10 to +7.139e−10, thermal-gradient −2.542e−8 to +2.505e−8,
face adiabatic-gradient −1.190e−10 to +1.107e−10, radiative-gradient
−1.776e−15 to +8.882e−16. Independent direct radiative diffusion fraction
residual −2.608e−11 to +5.591e−11, source-partition relative radiative and
convective flux error maxima 6.580e−10 and 2.013e−10. Reconstructed source
hydrostatic residual −7.439e−8 to +8.680e−8, thermal-gradient −8.923e−8 to
+7.167e−8, adiabatic-gradient −5.242e−5 to +4.617e−5, radiative-gradient
−2.438e−7 to +5.764e−7. Source direct radiative flux fraction difference
−5.766e−7 to +2.442e−7, source convective fraction −2.421e−7 to +5.748e−7;
separate non-tiny component maxima 3.801e−5 (convective) and 5.748e−7
(radiative). These are source consistency checks with prescribed archive
geometry, temperatures and luminosity, not a prediction of those fields.

Geometry gate fails: only 684/776 midpoint mass differences and 718/777
cell geometry controls meet the frozen 1e−6 relative criterion. Largest
relative mass differences are 7.333e−5 and 6.766e−5 respectively. Stable
shell volume/density error ≤2.270e−9 and maximum midpoint mass error
relative to stellar total ≤6.005e−16; total mass closure 6.661e−16; sum
of fractional cell masses 1.0000000000000007. Subtraction of nearly equal
outer mass coordinates is a plausible numerical explanation, not yet
independently localized against source definitions. The original relative
failures remain.

Energy gate fails: archived luminosity difference 3.3776920187098774e33
versus independently summed prescribed cell heating/cooling
3.3771633166792684e33 erg/s, signed residual +1.565521063189584e−4,
exceeding 1e−6. Only 1/777 local unfloored balances qualifies. Worst is
zone 591: archived luminosity change −2.979671335853362e27 versus
prescribed +2.9603066739591157e27 erg/s, signed relative −1.9935010745;
the display-only floor does not remove this discrepancy. Do not infer
an unlogged energy term or change the normalization. Source definition,
energy-equation option, temporal history and face indexing need separate
investigation before an actual matched energy-conserving structure model.
Overall qualification is false, with no new production route or M3 closure.
