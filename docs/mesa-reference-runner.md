# Isolated MESA 26.4.1 EOS/opacity reference build

M3's acceptance requires independently calculated, genuinely matched
stellar models. The direct FreeEOS reference has an exact missing-element
limitation; raw OPAL interpolation is not an adequate cool EOS.
The next experiment therefore tries the official MESA EOS and opacity
modules, before attempting to couple an independently implemented
stellar evolution solve to a common microphysics model.

This is **a build/driver smoke test only**, not validation of EOS/opacity
physics or a matched trajectory. The separate research workflow is
restricted to the same-repository branch
`research/m3-mesa-reference-build`; it does not change required CI,
branch protection, publishing, or normal development workflows.
No user-host machine or persistent build install is modified.
The runner is limited to 150 minutes and uploads only small reference
evidence (checksums, logs and the smoke report), not MESA code, SDK,
tables or linked binaries.

The official [MESA 26.4.1 source release](https://zenodo.org/records/19722306)
is approximately 2.3 GB compressed, with published MD5
`994fd28f38da92efc80e38ca11d8317b`. The
[MESA SDK 26.3.2 Linux release](https://zenodo.org/records/19210930)
has author MD5 `15b90f53f5502550a24f2d2bbf4c6f65`.
These checksums are frozen before fetching, and SHA-256 checksums are
recorded before extraction. The [installation instructions](https://docs.mesastar.org/en/26.4.1/installation.html)
require at least 20 GB free for a full build; the disposable runner
requires 25 GiB before download, reclaiming only preinstalled runner
SDK directories when necessary. In the earlier cloud session MESA
download endpoints returned HTTP 403 and there was less than 20 GB
free. Do not retry the same failing download or disk configuration
indefinitely.

The script follows the official 26.4.1 install sequence through EOS
and kap, retaining each upstream module's build and tests. It does
not yet build MESA/star or calculate an evolution track. The small
independently authored Fortran probe is compiled using the published
kap test makefile's sample target, without replacing physics source.

## Driver smoke protocol

The probe passes all 16 existing STEL-EVO isotope baryon fractions
directly to the public MESA `eosDT_get` and `eosPT_get` interfaces.
Unlike the direct FreeEOS public elemental mapping, these accept
the complete isotope set. MESA's `chem_lib.basic_composition_info`
documents baryon fractions and mass correction, so no FreeEOS-style
atomic reference density transformation is applied to MESA input.
Query both the total opacity (`kap_get`) and radiative opacity
(`kap_get_radiative_opacity`), with the Type2 branch disabled for this
smoke test. Report source blend fractions, gas and total pressure,
internal energy, entropy, Cv, derivatives, opacity and recovered
density from the gas-pressure inversion.

MESA `lnPgas` excludes radiation, whereas its internal energy and
entropy include it, as seen in the official EOS sample. The total
pressure adds the module's photon pressure once. MESA kap's documented
composition derivative output is currently zero because it is
unimplemented; do not interpret that as physical independence from
composition. The opacity source's presumed heavy-element distributions
still limit physical applicability even though the public interface
accepts isotope arrays.

Smoke inputs are existing mixed initial composition at 100 g/cm³,
15 MK and at 1e-7 g/cm³, 6000 K, plus a manufactured 1 MK case with
positive trace Li7/Be7/B8/F17. The latter is an interface control,
not a frozen physical track. The smoke requires all three finite
locally positive states and pressure inversion within 1e-6 relative,
EOS blend fractions summing to one within 1e-6, and no Type2 fraction.
This numerical smoke specification is not the M3 convergence or
cross-code gate.

After a successful build, use independent state controls to check
the energy convention across abundance change, EOS/opacity coverage,
and component fractions. Freeze a same-physics initial isotope
profile (with explicit inert species or stated independently bounded
table approximations), exact MESA EOS/kap controls and shared
microphysics data, and compare independently solved 1 solar mass
evolution before touching the predeclared 3 solar mass holdout.
A failure to download/build/probe is evidence of the infrastructure
blocker, not authority to change scientific tolerances, substitute a
different MESA version, or claim agreement with MESA.

No M3 issue is closed by this experiment. M4 remains gated.
