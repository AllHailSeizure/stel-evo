# Frozen next research diagnostic: actual MESA archive mass cancellation and energy observability

Run only after exact #83 source/installed review and merge. Authenticate its
negative report and recompute all original records unchanged; no replacing
or normalizing any original gate. Old pinned r24.08.1 exact profile_getval,
star_utils and controls.defaults; current pinned r26.4.1 hydro_energy and
eps_grav context only (not claimed old implementation). Same exact old
profile, all 777 cells and 776 internal faces, no new native source data.

Source mass definitions: set_qs recurrence q(1)=1; q(k)=q(k-1)-dq(k-1),
with documented alternative surface/center accumulation branch if recurrence
leaves [0,1]. set_m_and_dm: m=M_center+q*xmstar, dm=dq*xmstar. Logged
mmid=(M_center+xmstar*(q-dq/2))/Msun. Independently classify source formulas
under explicitly conditional binary64 operations, M_center=0 and xmstar
=header star_mass*Msun; verify archived mass, midpoint, and q recurrence,
not infer unknown branches or force closure. Use exact Decimal binary64
inputs, an independent high-precision decimal inversion of logdq ± one
binary64 ulp (conditional log10 rounding, not bitwise exact unknown Fortran
libm), and a deterministic interval arithmetic enclosure of each rounded
operation; propagate one full ulp per rounded operation to be conservative,
not an empirically chosen tolerance. Compare logged mass and midpoint to
these enclosures and the independently computed q recurrence; no fitted
multipliers. For each adjacent pair compare true shell dm interval to raw
face-difference enclosure including recurrence rounding scaled by stellar
mass, reconstruction operation and subtraction error; for midpoint pair
likewise use q recurrence plus each dq/2, exact source weighted formula.
Quantify which of the 92/59 failures are consistent with these rounding
intervals, and flag any that are not. Last-cell central boundary separate:
no logged q(nz+1), report source formula and raw error but do not invent
missing recurrence. Preserve every original frozen relative failure, no
retroactive qualification. Synthetic near-equal binary64 values demonstrate
loss of significant digits, intentional inconsistency rejects, exact
ordinary values pass.

Source old profile definitions: luminosity is s%L(k), eps_nuc=s%eps_nuc(k),
non_nuc_neu=s%non_nuc_neu(k), eps_grav=s%eps_grav_ad(k)%val, total_energy
=eval_cell_section_total_energy(s,k,k)/dm. Old exact defaults 'dedt',
alternative 'eps_grav' = -De/Dt - P D(1/rho)/Dt plus derivative-dependent
composition term. No actual inlist or earlier state. Old star_utils explicitly
computes KE/PE rates from previous r,m,v and current fields. Current
r26.4.1 hydro_energy dL=(L(k)-L(k+1))/dm confirms same face direction
conditionally; includes prior internal energy, work and KE/PE, optional
sources, time-centered nonnuclear neutrino term, optional velocity-time
centering. Exact old hydro_energy unavailable, not substituting current
for old. All unavailable terms and controls must be marked unidentifiable,
not estimated from residual. Record raw independent signed mass-weighted
nuclear, gravitational, nonnuclear neutrino terms, separate positive and
negative component sums, actual L changes, signed remainder and unchanged
local/global gates, archive total energy inventory at one instant only.
No claim missing term is a particular known source. No normalization or
post hoc sign/redefinition. Independent `math.fsum` and separate Decimal
summation check ≤1e-12 per nonzero total component, with zero checks exact;
this is a numerical ledger parity only, not physical energy gate. Actual
MESA conservative history equation cannot be tested against a single
archived snapshot; keep actual M3 all-track acceptance unresolved.

After this observation-only localization, prioritize independently evaluated
conditional steady Cox transport on the archived convective envelope;
unknown old TDC history cannot be reconstructed. No M4 implementation.

## Actual source result: mass-rounding localized, energy gate still false

Frozen original face/geometry/energy analysis replayed byte-identically to
`896455e8577d03e5d9a1d4699fa536bf26e0acefbb15be73874575d17c05320e`.
New observational report SHA256
`d95233ec20f9817a072d9495f7af4bf4e7be3c725a5e8f1bbde65c63b72125df`.
All 776 adjacent pairs satisfy all seven independently derived arithmetic
interval conditions, including recurrence, outer/inner source mass and
midpoint, and both independently recurred difference predictions. **All
59 original cell face-mass difference failures and 92 original midpoint
mass-difference failures** are consistent with conditional source-defined
binary64 rounding, including one full ulp per operation; no empirically
chosen multiplier or threshold. Last central boundary independently retains
its original relative mass error 1.5359765681566273e−8; no missing central
q recurrence invented. This is a source-compatible localization, not a
claim of exact old compiler/libm or retroactive qualification of raw gates.

The logged gravothermal `eps_grav` is exactly zero in all 777 cells; this
does not establish a star has no change in internal or potential energy.
Actual component sums (erg/s):

| Component | Signed net | Positive | Negative |
|---|---:|---:|---:|
| nuclear | 3.3771633194757337e33 | 3.3771633194757337e33 | 0 |
| logged gravothermal | 0 | 0 | 0 |
| nonnuclear neutrino loss | −2.796465631526177e24 | 0 | −2.796465631526177e24 |
| original prescribed sum | 3.3771633166792684e33 | 3.3771633166792684e33 | 0 |
| archived actual L difference | 3.3776920187098774e33 | 3.3778889317954697e33 | −1.9691308559230393e29 |
| unknown remainder | +5.28702030609259e29 | 1.4679678087348503e30 | −9.392657781255911e29 |

Single-instant archive total specific energy integrated against cell mass
is −3.025532010049763e48 erg, not a time derivative. All 21 independent
float `fsum` and high-precision Decimal summations agree exactly after
conversion to binary64 of the same rounded per-cell values (summation
parity only; no claim of independently accurate historical rates). Only one
local energy control passes and original signed global residual
+1.565521063189584e−4 remains above 1e−6. Do not interpret the unknown
remainder as measured gravitational, convection, or other specific
heating. Old default is conservative `dedt`; actual inlist and prior states
absent. Current pinned energy equation provides conditional context only,
not proof of exact old code equivalence. No broad physical energy gate
closure, production changes, default model or matched M3 stellar track.
The next scientifically distinct control is a conditional steady Cox
convection comparison, which also cannot reconstruct the historical TDC
state from a single snapshot.
