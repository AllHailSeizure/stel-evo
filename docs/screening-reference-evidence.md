# M3 screening-source comparison (research only)

The strict `weak_debye` route is unchanged: the positive or negative active
pair exponent must lie within ±0.2 and pp/pep use different weak charge
sums. **No new network/evolution screening route.** This increment addresses
#13/#14/#16/#17/#18 with independent numerical evidence, not acceptance.
The genuine published 1M MESA history already demonstrates the weak gate
rejects some core CNO channels well inside the hot numerical domain. This
new experiment deliberately uses its representative density/temperature but
*manufactured exact compositions*, not unknown source isotopes or a matched
stellar run. No 3M holdout data examined.

## Actual native source routine, not full MESA

[Chugunov, DeWitt & Yakovlev 2007](https://doi.org/10.1103/PhysRevD.76.025028)
Eqs.19 and 21 are the one-component mean-field fit (with a comparison to
path-integral Monte Carlo for T/Tp>~0.2). The default MESA r26.4.1 mixture
implementation uses average ionic mass and ion number density with the
pair-sphere radius; this is not the original pure OCP or an explicit
polarizable-electron calculation. We compile the **unchanged** upstream
[`screen_chugunov.f90`](https://github.com/MESAHub/mesa/blob/c8c202662922a22b3efefa824473ad615c623afd/rates/private/screen_chugunov.f90)
with its unchanged `const_def.f90`, both sourced directly from exact commit
`c8c202662922a22b3efefa824473ad615c623afd` and independently pinned SHA256:

- screening routine `0ae97adff443cc034f38e410ddd6efc6f487a4e85cca8f17cb9af3c28fa8614d`
- constants `a709c4c5f757a0dc4cdc5451929ee566efc39d4b30be2f7d09c321e13cba827d`
- pinned upstream `rates/test/test_output` `107c17cb2301f5910a50ab8c212c84ba5c256d359e586b7bf4865f1c561e7c7a`

The small independent harness supplies only fields `den,temp,abar,zbar,rr,ntot,a_e`
and arithmetic `pow,cospi,sinpi`, plus precomputed cube roots. The actual
Fortran routine performs the full screening fit and analytic derivatives. No
MESA source redistributed; upstream is LGPL-3.0-or-later, build is local.
Compiler GNU Fortran Debian 14.2.0-19 (not the full frozen MESA SDK), GCC
linker and system Fortran runtime. The test harness does not compile or call
MESA's production composition, network, EOS, or star modules. The fit is
restricted in the Python reference to T/Tp>0.2, gamma<590 and h<295; no
source clamping or blend reproduced. A separate native pure-H limit returns
factor 1 exactly because the source explicitly returns early for zbar<=1.
That is reported as source-specific behavior, not a physically justified
absence of charges in fully ionized H or an allegation about a full MESA run.

Actual 302 native states: one original upstream He4+C12 golden, one pure H
identity, 300 hot mixed H/He/CNO controls with explicit Ne20/Fe56 spectator
moments. Density 1/20/100/114.186/200, T 5/14.6307/40 MK, H .7/.5/.2/.05,
positive pairs p+p, p+C12, p+N14, p+O16, He4+He4. Max independent Python vs
native relative factor error **6.6613e-16**; max derivative error
**5.5518e-12** in dimensionless form max(T|analytic−finite|,rho|analytic−finite|)/factor,
using five-point differences. Original golden native factor
2.382772793333060 vs upstream 2.3827727933330571; fresh dT
−4.613515452209964e−8 and drho 2.329799710001687e−5; archived respectively
−4.6135154522099626e−8 and 2.3297997100016832e−5. This original test point
is outside the candidate hot domain and is **source numerical parity only**.

## Independent mixed-ion and electron-response estimate

[Chugunov & DeWitt 2009](https://doi.org/10.1103/PhysRevC.80.014611), Eq.24
OCP free energy and Eq.25/A3–A4 weak-limit correction, with the quantum
argument scaling clarified in [Potekhin & Chabrier 2012 Eq.22](https://arxiv.org/abs/1201.2133)
(the CD09 printed Eq.23/A4 uses the symbol tau where the t scaling from
Eq.25 is intended). Implement the electron susceptibility from independently
verified ideal Fermi moments and the approximate PC12 Eqs.20–21 electron
screening multiplier on the CD09 corrected ion exponent. This is an
explicitly **composed** approximation, not the authors' full interacting
free-energy evaluation and not the MESA routine. CD09 actual strong fit
was trained at pair coupling gamma 1–200 and charge ratio up to 10; the
low-gamma appendix correction is a phenomenological interpolation recovering
the rigid-background Debye asymptote. PC12 studied dense C/O plasmas; applying
its approximate electron factor to this hot mixture is an investigation,
not a new verified stellar screening prescription. Test independent
quadrature of the analytic OCP free-energy derivative (81 states), and
independent electron compressibility via direct Fermi occupation-derivative
integrals, pair symmetry, dilute asymptote, source golden derivatives,
strict domain/unsupported charge rejection, and unchanged `weak_debye` gate.

Of 300 mixed controls only 15 have gamma>=1; max gamma 1.3441. Electron
response F(-1/2)/F(1/2) spans .61066–.99991; thus classical electron response
can be substantially different in hot controls. Maximum relative MESA
factor versus the composed estimate is 9.7717%; not a validation tolerance.
At *manufactured* H=.5, He4=.48, C=.006, N=.004, O=.006, Ne=.003, Fe=.001,
representative rho114.186 g/cm³ and T14.6307 MK:

| pair | gamma | classical weak h | Fermi weak h | native MESA factor | composed factor |
|---|---:|---:|---:|---:|---:|
| p+p | .06853 | .04831 | .04768 | 1.029806 | 1.044424 |
| p+C12 | .29191 | .28988 | .28608 | 1.246858 | 1.200369 |
| p+N14 | .32936 | .33819 | .33376 | 1.294804 | 1.226281 |
| p+O16 | .36549 | .38650 | .38144 | 1.343865 | 1.252447 |
| He4+He4 | .21757 | .19325 | .19072 | 1.160686 | 1.161663 |

This meaningful spread and the predominance of the weak/moderate regime mean
neither fit parity nor electron-response extension alone justifies switching
the production route. Especially, a positive ion pair is **not** a three-body
pep or electron-capture correction; all such reactions remain excluded from
the new diagnostic. Further work needs matched thermodynamic free-energy
chemical potentials and physical weak rates/screening convention. The strict
hot density/T EOS bounds, weak cap, full matching and M3 acceptance stay open.

## Reproduce

With exact pinned MESA ordinary Git objects (no LFS hydration), installed
STEL-EVO, GNU Fortran/GCC and standard Linux Fortran runtime:

```sh
python scripts/verify_screening_reference.py /path/to/mesa --output screening-report.json
```

The isolated compiler can also use `--compiler` and repeatable
`--compiler-arg=-B/path/to/compiler/tools/`. Actual native report SHA256
`38d8a1f822c879e142124c751ecfc086cd9eee079f4a7c64030b9c79eb4a02d3`
(compiler and platform are included; the numerical gate, not byte identity
across different compilers, is the control). The research script does not
modify the source checkout or install software. No external tables or
upstream source are committed to this repo.
