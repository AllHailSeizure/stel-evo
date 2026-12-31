# Dense H/He EOS source audit (research only)

This is an independent source diagnostic for #16/#18. It does not enable
production interpolation, advance composition, certify a stellar EOS domain,
or replace the frozen matched MESA 26.4.1 tracks. No gate is closed by it.

## Source and coordinates

- [Saumon, Chabrier & Van Horn 1995](https://doi.org/10.1086/192204), [original AAS Volume V index](https://aas.org/sites/default/files/cdrom/volume5/doc/files5.htm): the listed pure H and He 391,230-byte tables could not be retrieved from the primary server in this environment (HTTP 403). No unauthenticated third-party SCVH bytes used.
- [Chabrier, Mazevet & Soubiran 2019](https://doi.org/10.3847/1538-4357/aaf99f) (CMS19) and [Chabrier & Debras 2021](https://doi.org/10.3847/1538-4357/abfc48) (CD21). The latter paper points to the [authors' official data site](https://perso.ens-lyon.fr/gilles.chabrier/DirEOS/); its exact June 2021 v1 [archive](https://perso.ens-lyon.fr/gilles.chabrier/DirEOS/DirEOS2021.tar.gz) was successfully obtained from that site. Local immutable pin: 16,367,726 bytes, SHA256 `45f316790ce20d5d1ce0abee4db308521b5bfdc5526d0997141a2784834feeff`. The archive contains the earlier pure-species tables plus interacting H/He mixtures. Raw data are not redistributed (no redistribution license established). The script validates archive, README and all five used member hashes before reading.
- Pinned MESA source tree already contains these five input files as ordinary Git blobs (`eos/eosCMS_builder/DirEOS2021/`); not LFS and no hydration required. All five raw SHA256s were independently verified identical to the author archive. The effective-H table has different raw bytes (MESA removes the extra header/whitespace), but all 53,361 × 10 numerical entries agree exactly; it is inspected only for provenance and is never used as physical pure H. The optional source-directory argument verifies these results.
- The source README warns of rectangular-grid regions outside physical validity and numerical derivative oscillations; it recommends CMS19 additive-volume tables for low-mass stellar conditions rather than CD21 interacting tables because interaction corrections are small there. Its **effective** H table is only an intermediary for mixtures, never a true pure-H EOS; it is not read here. Only real pure-H, pure-He and actual fixed solar-like H/He mixture Y=.275, Z=0 are used. The other effective-helium compositions do not represent explicit metals.
- Native columns are log10 T (K), P (GPa), rho (g/cm³), U (MJ/kg), S (MJ/kg/K), four logarithmic derivatives at fixed P or T and the adiabatic gradient. GPa and MJ/kg each multiply by 1e10 in cgs. Pure density grid 121 x 281 (log rho -8 to 6), interacting density grid 121 x 241 (-6 to 6), pressure grids 121 x 441 (log P/GPa -9 to 13), each 0.05 dex. Exact source axes and finite shape are verified. A low-density/high-T source row excludes photon pressure (e.g. H at logT=8, logrho=-6 has P=1.65e10 dyn/cm², not approximately 2.52e17); radiation is added explicitly only to compare MESA total pressure and energy. CMS19 §§2 and 3 describe H energy zero at the molecular ground state and He zero at the isolated atom; no absolute energy matching to MESA is claimed.

## Thermodynamic algebra and comparisons

Let A,B be derivatives of log rho with respect to log T at constant P and log P at constant T, respectively; C,D the corresponding log S derivatives. Then matter chi_rho=1/B, chi_T=-A/B and c_v=S(C+D chi_T). Add photon P=a T⁴/3, U=3P/rho, S=4P/(rho T) and c_v=4aT³/rho; total chi_rho,chi_T are pressure-weighted, and Gamma3-1=P chi_T/(rho T c_v), Gamma1=chi_rho+chi_T(Gamma3-1), nabla_ad=(Gamma3-1)/Gamma1. This algebra does not force consistency among independently tabulated source columns. The test suite verifies it against a synthetic monatomic gas and gas+radiation, validates source ordering/checksum rejection, and checks additive volume against an analytic equal-P/T mixture.

Six exact pure H1/He4 states from pinned MESA 26.4.1 committed EOS test output (not a locally executed MESA oracle); other eight metallic and two 200 MK states are explicitly rejected. Pressure relative difference and Gamma1 absolute difference, versus MESA total:

| species | T K | rho g/cm³ | pressure relative | Gamma1 absolute signed | adiabatic gradient signed |
|---|---:|---:|---:|---:|---:|
| H | 1e6 | .01 | +.00072930 | +.00019794 | +.00013337 |
| He | 1e6 | .01 | +.00051519 | +.00018156 | +.00033143 |
| H | 1e4 | .1 | -.0148030 | -.0586612 | +.00005469 |
| He | 1e4 | .1 | +.00005673 | +.00534095 | -.00092707 |
| H | 1e5 | .1 | +.00707638 | **+1.141335** | +.1060904 |
| He | 1e5 | .1 | -.0296671 | -.0576982 | -.00141006 |

These are differences between sources, not an accuracy certification and not independent MESA execution. The fixed-composition/density temperature change 1e4 to 1e5 K cancels a common additive energy zero: H ΔE differs -0.40343%, He +1.15869%. Not a guarantee of composition-dependent energy conventions. Especially the H pressure agreement at 100 kK hides a severe derivative difference: table-derived Cv=1.30319746e8 erg/g/K; central difference of tabulated energy gives 2.98795361e8, entropy gives 1.64101033e8. The stencil is 0.05 dex and finite resolution/source spline and model differences cannot be cleanly separated. No fit correction or source smoothing here.

## Grid and mixing diagnostics

Sampled matter-only rectangular domain logT 4–7, logrho -5–1; 7,381 nodes each, all pass local finite stability checks (positive source compressibility, entropy-T coefficient, Cv, Gamma1/3 and gradient). This is **not** a proof of physical validity across the box. Centered stencil at adjacent exact source nodes; no independently finer source grid, so truncation and interpolation errors are conflated. Worst diagnostic disagreement:

| source | chi_rho absolute | chi_T absolute | energy Cv relative | entropy Cv relative | scaled Maxwell identity | entropy gradient absolute |
|---|---:|---:|---:|---:|---:|---:|
| H | .11793 | .11350 | 1.60561 | .28001 | .42300 | .0002894 |
| He | 2.33933 | .15021 | .98954 | .39676 | .39071 | .00000880 |
| Y=.275 | .15099 | .18639 | .80190 | .56274 | .64664 | .13354 |

Maxwell residual uses [dU/dlnrho - P/rho(1-chi_T)]/(P/rho). JSON contains medians, 95th percentiles and worst-node coordinates. These derivatives are not safe for an evolving EOS just because the selected source pressures agree.

Pinned MESA [`cms_resample.f90`](https://github.com/MESAHub/mesa/blob/c8c202662922a22b3efefa824473ad615c623afd/eos/eosCMS_builder/src/cms_resample.f90) derives Cv as `S*C-P*chi_T**2/(rho*T*chi_rho)` after its own interpolation; the same algebra applied to raw direct-density nodes here differs from Cv from entropy derivatives by a maximum 35.75498% H, 0.0022233% He, 29.47008% Y=.275 (p95 5.17978%, .0010328%, 5.93360%). At H 100 kK/.1 the preprocessing candidate is 1.37210727e8 erg/g/K, also far below the energy finite difference. These are consistency diagnostics on raw nodes, **not a reimplementation or run of MESA preprocessing**. Its stored adiabatic derivatives are overwritten by the [runtime evaluator](https://github.com/MESAHub/mesa/blob/c8c202662922a22b3efefa824473ad615c623afd/eos/private/eoscms_eval.f90) using total pressure and Cv after photon additions. CMS is experimental and disabled by default in the pinned MESA `eos.defaults`; the committed pure fixture is not evidence of a matching CMS mode. The actual MESA builder uses effective-H plus He for a blend, includes ideal mixing entropy and clamps several fields before resampling to density space. No upstream defect claim is made.

At each fixed Y=.275 T/rho node use its exact source matter P, linear log interpolation in the two separate pure-species pressure isotherms with no extrapolation, and compare additive volume `rho=1/(.725/rho_H+.275/rho_He)` and energy `.725 U_H+.275 U_He` against the interacting mixture. No entropy of mixing comparison: it requires its own convention and derivatives; additive volume by itself does not imply thermodynamic consistency.

| T K | rho g/cm³ | density relative | U relative |
|---:|---:|---:|---:|
| 1e4 | .1 | -.0426683 | -.0865657 |
| 1e5 | .1 | +.0836172 | -.00683309 |
| 1e6 | .01 | +.000012853 | +.000002609 |
| 1e6 | 1 | -.000011411 | -.000017692 |
| 1e7 | 10 | -.000013405 | -.000000259 |

This quantifies why the AV approximation is promising at hot, ionized conditions, but cannot silently replace the interacting composition at cool partial ionization. A full composition route needs an explicit metal mixture, source-matched opacity and EOS conventions, and consistency of entropy and composition derivatives; the reference MESA track run is still missing.

## Reproduce

Obtain the exact archive from the official URL above; the MESA fixture is `eos/test/test_output` from tag commit `c8c202662922a22b3efefa824473ad615c623afd`, SHA256 `fb6ed316e61b3da257cc3f2923317a82c9d413e902646051fa237d705be6769a` (ordinary small Git source output, not LFS hydration). In a checkout with the installed package:

```sh
python scripts/verify_cms_eos_reference.py DirEOS2021.tar.gz /path/to/mesa/eos/test/test_output --mesa-cms-source-dir /path/to/mesa/eos/eosCMS_builder/DirEOS2021 \
  --output cms-reference.json
```

Actual report SHA256 with the optional MESA source directory: `9fe7364fc09b980ecfea5517fad2724445b71357e3b6317b7e7595c72f35dc90`. No generated data are committed; see related issues for the current gates.
