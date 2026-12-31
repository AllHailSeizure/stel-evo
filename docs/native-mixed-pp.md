# Fixed-volume mixed native EOS reduced pp-I evolution control

Research-only #14/#16/#17/#18 follow-up. The
[original numerical composition derivative gate](mesa-composition-energy.md)
remains **failed** at 0.1%; [localization](mesa-composition-interpolation.md)
showed almost all mismatch comes from the original MESA X interpolation.
This deliberately different route uses direct native original FreeEOS with
changing supported isotope composition, not the sparse numerical source table.
It is a **manufactured fixed-baryonic-volume one-zone reduced bare pp-I
control**, not a star, complete hydrogen-burning network, MESA-equivalent EOS,
screened rate validation, or main-sequence track. Nothing is coupled into
production evolution or defaults.

## Frozen input and source provenance

Take exactly the innermost finite archived profile zone764 of the previous
183-cell radiative source interval: baryonic density117.81149043792583 g/cm³,
temperature14,726,469.568255091 K. Archived H1 baryonic mass fraction
.4768155296069089, He3 1.8319297111529866e−5, He4 .5026165922801389;
C12/N14/O16/Ne20/Mg24 fixed at exact archived values. Same profile SHA256
`1a04ac50da99d9d6727ba75638a3433296dd2d841907cb4d32feecfeb7d6d52b`,
zone-ID hash `bccbc712e7fe6415c25b2740ce56203cba5307f2dbfe358d4d211ea0c8571964`.
Physical composition uses exact supported isotope AME2020 neutral mass
mapping. Native original FreeEOS2.2.1 archive SHA256
`a0c323a8a735c899db5e71f0286ce82ba262cc56382f5eb0dbe8432dc5b041e9`,
original independent native wrapper SHA256
`8ede463d03e13af51b4e956672fb25af4e402fbe6a9227ee2611c8edd5eaf183`,
source constants and original H2 energy gauge files pinned as in prior
energy study. Exact stored REACLIB source 2025-03-30 rate SHA256
`24e1f37c502cf8521109b7dd91cb73d2d4acf38f94ffd1fe1fb1e4beec3ba862`,
AME2020 mass SHA256
`2f202b6407b9c47bcf390445c663d783280fb4636d44891ad8f902fe91f68959`.
No original author's source, data, or binary redistributed; the research
script requires the existing explicitly authenticated external evaluator.

Only three reactions admitted:

- pp: p+p→D, with bare candidate pp rate and candidate reaction neutrino;
- pD: p+D→He3, bare rate;
- He3He3: He3+He3→He4+2p, bare rate.

Independent scalar REACLIB polynomial summation of these exact stored sets;
collision factors 1/2 for identical pp and He3-He3, density and molar
abundances explicit. No use of the complete-network RHS or discarding
positive species from it. Pep, pp-II/III, hep, CNO, all other reactions,
screening, thermal neutrinos, diffusion and mixing are **not represented**;
CNO members of the supported physical mixture are held exactly fixed along
with Ne/Mg spectators. This is not physical confirmation of any weak rate or
neutrino energy distribution. Neutral atomic pp Q includes the established
neutral mass accounting, with candidate pp neutrino .2668 MeV per event
tracked separately, not subtracted twice.

The archive has no explicit D. Before integrating, set an analytic initial
bare pp/pD balance `Y_D=.5(k_pp/k_pD)Y_p` and `Y_p+2Y_D=X_H1_archive`,
not an observed/fitted abundance. H baryons conserved; other isotope fractions
unchanged. Actual Y_D0=1.742968257599877e−18 mol/g. This equality is only an
initial numerical condition; D is evolved dynamically thereafter. Original
bare rate domains 1..200 g/cm³, 5e6..4e7 K, and original hot EOS bounds
logρ−.25..2.3, logT6.5..7.3, logQ−1.25..−.18 checked for both baryonic and
converted atomic density; no source table fallback or extrapolation.

## Coupled fixed-volume energy and isotope coordinates

At each changing physical composition recompute neutral atomic mass factor
C = ΣYᵢmᵢ/u, ρ_atomic=Cρ_baryonic, and specific baryonic internal energy
`C e_native`. The original native FreeEOS source chooses molecular H2
reference; transform to neutral atomic ground-state energy using
`E=C e_native−H2_GAUGE_PER_MOL*(Y_p+Y_D)`. H2 offset is the original source
2.1603540811853767e12 erg/mol H nuclei; **D counts as a nucleus, not twice by
mass fraction**. This follows the elemental source gauge (it does not infer
separate isotope-dependent molecular binding). Electron thermal/ionization
energy stays in E; neutral atomic rest release and candidate reaction
neutrino energy are separate reaction-extent ledgers. Native pressure and
Cv must be positive and thermodynamic identities pass at every trial;
no missing unsupported element (e.g. Li7) is silently dropped.

At fixed baryonic density and volume, with no PdV work or imposed heat
sink, solve strict source energy constraint

`E(T,Y)=E(T0,Y0)+Q·ξ−ν·ξ`.

Native source monotone positive Cv and explicit bracket lnT0±.02 checked;
if the target no longer brackets, fail, do not expand it. Each source call
is capped (5,000 per solve including independent endpoint evaluations).
Record numerical isotope energy and reaction energy separately; no
numerical MESA derivative substitution or molecular gauge double counting.

Evolve log(Y_D/Y_D0) and two scaled cumulative extents ξ_pp, ξ_33, with
ξ_pD=ξ_pp+Y_D0−Y_D recovered by exact D ledger. Other three H/He abundances
follow the full three-channel stoichiometric matrix, leaving all fixed
species exact. This is a true reduced rate evolution, not a net imposed
H→He fraction or continuing equilibrium assumption. D RHS evaluates
`f_pp−f_pD = −f_pp expm1(log(Y_D/Y_D,eq))` with instantaneous source bare
balance only to avoid near-cancellation; the log abundance is integrated,
not set to equilibrium. Extents and actual accepted abundances nonnegative,
accepted cumulative extents monotonic; no state clipping or renormalization.
Solvers' internal numerical extent trials are not accepted trajectories.

Fixed duration1e11 s (~3,169 years of the manufactured box, not a stellar
age), scaled time τ∈[0,1]. Predeclared BDF max τ-step .25 and .125, Radau
.125, rtol1e−7, atol1e−9 on the scaled log/extent variables, no alternate
seed or retuned conditions. Gates: accepted baryon, charge (ΔYe=−ξ_pp)
and stoichiometry absolute ≤1e−12; fixed composition exact; AME neutral
mass-release relative ≤1e−6; accepted path E error scaled by deposited heat
(with E0×1e−6 floor only for tiny initial heat), and final full deposited
heat relative error ≤1e−6. Independent Simpson 17/33 dense-solution flux
quadrature and BDF/Radau endpoint/time-refinement variations ≤1e−4; endpoint
native parser/rate parity ≤1e−12 and Cv finite difference ≤1e−5. The extent
quadrature is an independent integration of the same dense numerical
trajectory, not an independent physical rate source. A separate batch
native source parser and thermodynamic finite differences check the endpoint.

## Actual all three frozen solves qualified

| Control | BDF Δτ≤.25 | BDF Δτ≤.125 | Radau Δτ≤.125 |
| --- | ---: | ---: | ---: |
| Accepted steps | 27 | 29 | 12 |
| Original native state calls | 728 | 768 | 811 |
| Final T (K) | 14733001.4362914 | 14733001.4362956 | 14733001.4362988 |
| Deposited heat (erg/g) | 1.104013919702e12 | 1.104013920411e12 | 1.104013920946e12 |
| Final E−E0/heat relative error | 3.006e−12 | 4.938e−12 | 7.327e−13 |
| Independent AME mass release relative | 2.259e−10 | 1.123e−10 | 3.308e−10 |
| Simpson extent quadrature relative | 3.557e−9 | 2.002e−9 | 4.517e−15 |

Fine BDF initial E=2.477755382328820e15 erg/g; final
2.4788593962492255e15. Gross neutral-atomic Q1.130000125561081e12 erg/g,
candidate neutrino2.598620515012935e10, separately deposited
1.104013920410951e12. Temperature increases **6,531.868 K** (~0.04435%)
under the artificial fixed volume; p/H mass fraction decreases
2.295865225e−7, Y_He3 changes +2.769144190e−8 mol/g, Y_He4 changes
+3.662804920e−8 mol/g; D changes −3.942995838e−22 mol/g (d evolves rather
than being set to equilibrium). C changes from 1.0040531833065822 to
1.0040531820492875 and atomic density from118.28900200429243 to
118.28900185616864 g/cm³, while baryonic density stays fixed. All fixed
CNO/spectator inventories remain exact.

Across all three controls: baryon residual ≤4.441e−16, charge ≤1.779e−16,
stoichiometry ≤5.138e−17; accepted energy scaled ≤2.805e−9; independent
Simpson 17/33 refinement ≤3.677e−13; source identity ≤5.330e−15. Endpoint
independent batch parser reproduces native energy/Cv/P exactly, independent
Cv finite difference ≤1.789e−9, separate public bare rate parity ≤7.193e−15
(initial and endpoint). BDF refinement max relative 4.040e−9 across endpoint
abundance changes, extents, heat, T; BDF-vs-Radau maximum7.143e−9. No source
support violation or evaluation cap approached. These are numerical and
thermodynamic energy-conservation controls **within the deliberately reduced
bare model**; they do not establish physically accurate stellar heating,
weak corrections, all reaction branches, coupled spatial transport, stellar
atmosphere or either MESA matched track. The 0.1% numerical source derivative
gate remains failed; this explicit different physical native route is not
used to bypass it or alter M3 acceptance.

## Reproduce

Run `scripts/verify_native_mixed_pp.py --new … --old … --profile … --driver …
--author-archive … --author … --mass … --report …` using uniquely authenticated
external files from the previous source studies, without changing the
predeclared fixed input, model constraints or gates. The report preserves
all three frozen solver outcomes, numerical ledger values and comparison
metrics, including any failure. No production coupling, release or milestone
closure.

Source and independently installed complete reports are byte-identical,
SHA256 `a9baada89453c1184e47a103e8cfc50ee412022b57ef870f6defe56e1d9ebe49`.
The final explicit fixed inventory check passed every accepted state of all
three solutions, and every previously obtained numerical pilot value was
unchanged. Full installed suite **239/239 passed** (four new offline exact
reduced stoichiometry, D seed, molecular gauge, strict source rejection and
analytic manufactured EOS energy-inversion controls). Passing those tests
does not turn the prior separate scientific derivative false gate into a pass.
