# M3 pep/pp normalization and physical-domain audit

Research comparator audit for #13 and #14. This does not implement a new
weak-rate evaluation, amend frozen acceptance thresholds, or change
production rates. The printed SFIII equation is retained, not silently corrected.

## Source normalization

Bahcall and May ([1969](https://doi.org/10.1086/149886), p507, Eq29b,
30,32 and Table 1 p508) evaluated a continuum electron phase-space
integral without a collective plasma correction. The primary scan was
inspected, including the printed 0.02T6 term (indexed OCR reads 0.027).
The ADS direct PDF endpoint redirected to SciX HTML, so this is numerical
evidence transcribed from the indexed scan, not authenticated source bytes.

For fully ionized H/He, 1+X=2Ye. The historical Eq30 coefficient of the
rate ratio divided by rho*Ye is 1.07e-4 T6^(-1/2) I(2/sqrt(T6)), with
I specified by Eq29b. Eq32 approximates this as
1.102e-4 T6^(-1/2)(1+0.02T6). Solar Fusion I
([1998](https://arxiv.org/abs/astro-ph/9805121), Eq19) preserved that
approximation. Solar Fusion II ([2011](https://arxiv.org/abs/1004.2318),
manuscript Eq41,45,46) instead attributes re-centered factor
1+0.02(T6-16) with the same uncentered normalization to SFI. It multiplies
by the rounded radiative ratio 1.042/1.016 reported in connection with
[Kurylov et al.](https://doi.org/10.1103/PhysRevC.67.035502).
[Solar Fusion III](https://arxiv.org/html/2405.06470v2) Eq20 preserves
the latter printed result. Algebraic re-centering requires changing
both coefficient and slope: 1+0.02T6 = 1.32[1+(0.02/1.32)(T6-16)].
This is an apparent source-chain inconsistency, not a confirmed
published erratum. The reconstructed historical times rounded correction
is a diagnostic, not a new recommended or exact modern rate.
No author correspondence or independent modern evaluation is claimed.

Reproduce:

    python scripts/verify_pep_source_chain.py
    python scripts/verify_pep_source_chain.py --mesa-raw /path/to/mesa/rates/test/test_output

The second command strictly authenticates the raw committed MESA 26.4.1
test output at source commit c8c202662922a22b3efefa824473ad615c623afd
by SHA-256, not an execution of MESA or matched stellar track.

Actual controls:

* Sixteen original Table 1 numbers compared against adaptive integral
  and independent 128-node Gauss-Laguerre, numerical discrepancy at
  most 1.102e-5 relative; printed Table 1 deviation at most 0.521%.
  At T6=10.1,12,14,15.9, Eq32 and direct Eq30 agree within 0.373%.
* Historical Eq32 times rounded radiative ratio is 32.09–36.31% above
  printed SFIII Eq20. Frozen bare REACLIB ratio 23.76–30.68% above the
  latter is 4.13–6.30% below the reconstructed source. Neither
  discrepancy certifies physical accuracy. SFIII range is strictly 10<T6<16.
* At T6=10, historical comparison admits the endpoint but SFIII does
  not. MESA committed raw ratio is 4.1886536423e-5 per rho*Ye,
  0.327% above original Eq30 and 2.335% below reconstructed historical
  Eq32 times rounded radiative ratio. No SFIII number at that endpoint.

## Separate weak collective screening and energy conventions

Kushnir, Waxman and Chugunov ([2019](https://doi.org/10.1093/mnras/stz904),
Eq14–16) derive distinct pp enhancement and pep suppression for
nondegenerate electrons whose wavelength is short relative to Debye
length. Their exact illustrative solar center (16 MK, 150 g/cm3,
H=.36 and He=.64) independently gives classical h=0.04660892:
pp +4.7712%, pep -4.5539%, ratio 0.910995. The authors explicitly
discuss comparable wavelength and Debye length as a limitation,
with solar-condition evidence suggesting few-percent accuracy.
Here the ratio is .83163 and classical occupancy indicator n_e*lambda_e^3/2=.19874.

Across 32 manufactured H/He combinations (H=.36,.7, density
1,10,100,200 g/cm3, four strict overlap temperatures),
independent SI constants and cgs conversion reproduce frozen
weak-Debye pep/pp factor to 1.58e-10 relative. Electron thermal
wavelength over Debye length spans .0683–1.5964 and classical
occupancy indicator .00134–.6604. All pair exponents in this control
lie below .2; that alone cannot guarantee nondegenerate electrons or
scale separation. No extension or weak-model switch is justified.

[Bahcall 2002](https://doi.org/10.1103/PhysRevC.65.025801) Table I reports
solar-profile-averaged neutrino energies including thermal electron/ion
motion and atomic ionization effects. Five frozen channel means match
the printed numerical values exactly; two differ by 0.3 and 0.4 keV
at the printed rounding precision. This source does not list F17.
These are not local temperature-dependent spectra. Existing neutral
atomic masses yield gross pp and pep Q=1.442219233 MeV; subtracting
the respective means leaves 1.175419233 and -0.002780767 MeV heat per
initiating reaction. Negative local pep heat is compatible with
thermal energy carried by its neutrino, not negative total pp-I
chain heat. The same gross 26.730968386 MeV for zero, one or two pep
initiations yields heat 26.197368386, 25.019168386 or 23.840968386 MeV.
This is a ledger control, not a local spectral prediction. Full
temperature/density-dependent weak rates and energy losses, and genuine
matched M3 evolution, remain open. No M4 gate change.
