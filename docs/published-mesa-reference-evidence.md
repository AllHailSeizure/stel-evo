# Recovered published MESA 26.4.1 source and 1M trajectory evidence

This M3 increment documents two independent, authenticated inputs for #13/#14/#16/#17/#18, **not a locally executed MESA build, not a same-physics cross-code comparison, and not M3 acceptance**. The held-out 3M case was not inspected or used. No raw external data are committed or redistributed.

## Provenance and access

The pinned [MESA release 26.4.1](https://docs.mesastar.org/en/26.4.1/installation.html) is tag commit `c8c202662922a22b3efefa824473ad615c623afd`, official archive MD5 `994fd28f38da92efc80e38ca11d8317b` ([Zenodo 19722306](https://doi.org/10.5281/zenodo.19722306)). Prior full source download here failed HTTP403 / CI HTTP429; we did not hydrate bulk GitHub LFS. Research-author Josh Speagle's [SPYRES/FlexMESA audit #141](https://github.com/joshspeagle/SPYRES/issues/141) records executable reference generation from that exact release, compiler and verified source archive, with actual published history files and source data. The independently accessed [publisher `data-v1` release](https://github.com/joshspeagle/SPYRES/releases/tag/data-v1) and [pinned manifest commit](https://github.com/joshspeagle/SPYRES/tree/e8f174be6069c875c66cae97033b8042324a115b) are the origin of the two archives here. The publisher repository is GPL-3.0; MESA is LGPL-3.0-or-later; individual upstream numerical libraries and data may have separate terms. We use the published files for local scientific research, no redistribution or relicensing of source tables or histories.

| archive or manifest | exact size bytes | SHA256 |
|---|---:|---|
| `rates_data_raw_v1.tar.zst` | 21,917,169 | `d63ea012afe07fd6a2a8ccd03d96c31b4566d67d45b39918b8ba1d89ceac2fd9` |
| `rates_data.sha256.tsv` at pinned publisher commit | 10,741 | `60a1d0cc1fdac07db275e33a5195eb6877b4efafc1b2fa6b1f62edd241ecfb96` |
| `mesa-histories-v4.tar.zst` | 308,800,505 | `0d3ce7d5a9167faedf95ec0f0a388f51ab889452daeb1082d0ccc0336aa2f912` |
| `mesa_histories.sha256.tsv` at pinned publisher commit | 1,083,294 | `4c790d2c179ced9becb9d578353fc58e24c461765a2541012efbeadadb5d3366` |

Both complete archive byte lengths and SHA256s verified from the public research-author release metadata and actual downloaded bytes. Per-file manifest digests are captured from the pinned commit. Rates audit checked **all 92** members (102,485,755 uncompressed bytes): 78 ordinary authoritative MESA pinned Git blobs match byte-for-byte (read directly from the exact commit, not the worktree), 14 LFS pointers match exact authoritative SHA256 and length (including original S13 Be7 capture HDF5 and Suzuki files). No GitHub LFS hydration. The release's transformed EOS and opacity binary formats do not provide the exact full original Fortran data tree, and the documented Docker recipe requires the original official release archive; no complete executable obtained from these assets. The exact raw rates inputs can be used for later source-matched evaluation, not taken as evidence that the candidate REACLIB/network/screening physically agrees or that a standalone MESA rates library has run (its build also depends on the EOS modules).

The 1M H-burn history is not individually committed in the current publisher tree. Verified whole compressed archive once, then selected only 10 files (254,333 bytes total): provenance, summary, pre-MS and H burn histories, four inlists, command and test-hub log. Exact hashes for all 10 in the generated report, notably H burn stage history **109,630 bytes, SHA256 `7dcd6b5138515506ef55055eef0e13511ed0a8de33539efd27db20ebd871df1c`**. All four selected run inlists are identical byte-for-byte to the immutable ordinary Git blobs from pinned official MESA.

## Actual independent MESA stage, not STEL-EVO

Publisher provenance and history header identify Fortran MESA `r26.4.1`, MESA SDK x86_64-linux-26.6.1, GNU Fortran15.2.0, CRMATH, no FMA contraction emitted, four OpenMP threads, unmodified inlists, no externally imposed step cap. Independent publisher records 26 built and self-tested modules. This comes from the author's actual run and verified released files, not our own MESA execution. SDK differs from our originally planned 26.3.2; do not treat as matched toolchain.

Actual source stage is official `star/test_suite/1M_pre_ms_to_wd/LOGS_to_end_core_h_burn/history.data`; initial 1.0 M☉, Z=.02, source center H1=.7, He4=.2799702; opacity `gs98`, `use_Type2_opacities=.true.`, `log_L_lower_limit` pre-MS initialization, then load `start.mod`; H-stage `energy_eqn_option='dedt'`, required termination `xa_central_lower_limit` for `h1` value .0001. See the [official test-suite description](https://docs.mesastar.org/en/26.4.1/test_suite/1M_pre_ms_to_wd.html) and [source inlist](https://github.com/MESAHub/mesa/blob/c8c202662922a22b3efefa824473ad615c623afd/star/test_suite/1M_pre_ms_to_wd/inlist_to_end_core_h_burn). Reimers/Blocker wind scalings .8/.7 enabled and angular-mixing options differ, while default screening is Chugunov and MLT alpha=2. Source mixture, network/EOS/opacity and transport are not frozen matched STEL-EVO controls. History is sparse: 31 recorded rows, model2 to295, actual H-stage 294 steps, no retries, source testhub reports 1.28 min. First star_age=2.2e-5 yr (pre-MS origin), not the independently agreed equilibrium H-burning age zero; no cross-code age alignment. Source model mass decreases to .9968073 M☉, unlike fixed baryonic candidate.

### Standard-MESA sanity bounds

Per [pinned MESA history column definitions](https://github.com/MESAHub/mesa/blob/c8c202662922a22b3efefa824473ad615c623afd/star/defaults/history_columns.list), star_age in years, star_mass M☉, log_L and log_R base10 solar L/R, log_Teff and log_center_T base10 K, log_center_Rho base10 g/cm³, mass_conv_core M☉. `pp`/`cno` are base10 luminosities of *whole-star* reaction categories, not core-normalized profile fractions. `conv_mx1/2` record the two largest convective regions in m/M; not a complete radial profile. The H=.5,.2,.05 rows below are linear interpolation in sampled center_h1 of the source's stored history columns (log quantities remain logarithms until converted). Each actual bracket and age endpoints are retained, no extrapolation. The final H≤1e-4 row is the actual termination model, not interpolated.

| center H | age from original start Gyr | L/L☉ | R/R☉ | Teff K | Tc MK | rho_c g/cm³ | PP/(PP+CNO), whole star |
|---:|---:|---:|---:|---:|---:|---:|---:|
| .5 | 2.71166 | .86171 | .94880 | 5709 | 14.6100 | 113.514 | .99441 |
| .2 | 6.17551 | 1.13126 | 1.05855 | 5786 | 16.8925 | **206.623** | .95812 |
| .05 | 7.63826 | 1.28617 | 1.12797 | 5788 | 18.3820 | **304.347** | .86239 |
| 9.94634e-5 actual | 9.26291 | 1.55488 | 1.24945 | 5766 | 18.8223 | **564.157** | .71142 |

The interpolated brackets are model190→200 (H .59770→.49644, age1.437→2.758 Gyr), 220→230 (H .29316→.19080, age5.192→6.273 Gyr), and 240→250 (H .08791→.02232, age7.238→7.930 Gyr); these are coarse bounds, not precision age measurements. Tiny non-monotonic H difference 1.11e-16 near pre-MS from floating-point roundoff; exactly one downward crossing per chosen event. Core convection absent at each chosen event; first two reported convective regions include the outer zone (end mass fraction .02282). No radial profiles are present in this selected archive, so H/He composition profiles and core-integrated PP/CNO gate remain unavailable.

**New blocking evidence:** the present hot candidate microphysics/EOS domain is rho<=200 and T>=5 MK. This standard MESA central density alone exceeds 200 before H=.2: actual models220→230 bracket rho168.408→210.837 with H .293156→.190804; log-density interpolation finds crossing age~6.01881 Gyr and H~.214841. The endpoint central density 564.157 exceeds the current strict cap by 2.82x, besides the much cooler envelope. Do not relax the domain to make a run finish: extend and independently validate relevant full mixed EOS, rates, opacity and envelope physics before accepting any real 1M trajectory. We cannot use this published source as the frozen matched M3 comparator (winds, age, model physics differ), cannot evolve STEL-EVO using the imported history, and do not inspect/use the held-out 3M case.

**Separate screening blocker inside current domain:** in candidate `weak_debye`, pair exponent `Z1 Z2 e²/(kT λ_D)` uses `λ_D^-2=4πe²ρ/(m_u kT)(Y_e+ΣZ_i²Y_i)`, with a strict active-pair cap .2. Construct a lower bound from only the source-reported H1, He4, C12, O16 baryonic fractions, ignoring every other nonnegative ionic/electronic contribution. Nine actual models 140–220 already lie inside the present 5–40 MK / 1–200 g/cm³ numerical box and positively contain H, C12 and O16: lower-bound exponents C12+p .27075–.34327 and O16+p .36101–.45770, hence both exceed .2 irrespective of omitted positive charge moments. Example model200 H=.496439, rho114.186, Tc14.6307 MK gives lower-bound .28552/.38069. This is a statement about the candidate formula's fail-closed gate, not the true physical screening factor or MESA's Chugunov implementation. Extending density alone cannot solve the matched-physics problem. Preserve the weak cap and validate a separately named stronger/mixture screening route, including electron response and pp/pep weak conventions.

## Reproduce the source audit

Obtain the two exact public research-author release files above, their exact manifest files from the pinned publisher commit (`src/spyres/data/bundle_hashes/`), and the ordinary MESA Git checkout at the exact frozen commit with LFS hydration disabled. The script reads the archive in streaming mode; no full archive filesystem extraction, selected case only, no new source redistribution. Optional local `zstandard` Python dependency is used solely for this researcher script, not STEL-EVO runtime.

```sh
python scripts/verify_published_mesa_sources.py /path/to/pinned/mesa \
  rates_data_raw_v1.tar.zst rates_data.sha256.tsv \
  mesa-histories-v4.tar.zst mesa_histories.sha256.tsv \
  --output published-mesa-source-report.json
```

The actual generated JSON report SHA256 is `78b9973a279f3ba6faef97a87a22899e234877c5c3e15a08da350dd23bc0bc0b`. This records published data provenance and source diagnostics only. Exact matched MESA executable, 1M and independently held-out 3M same-physics tracks and all M3 scientific gates remain open.
