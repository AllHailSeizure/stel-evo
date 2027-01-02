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

## Durable accepted-step journal

The standalone JSON state API above remains compatible (including schema 4
for the explicitly opt-in uniform spectator reservoir). It represents one
state, not the adaptive driver's history. For a long run, use
`stel_evo.evolution.evolve_durable` with a **new dedicated persistent
directory** outside the execution scratch area. The adaptive driver uses
the same numerical methods, acceptance limits and termination conditions
as `evolve`:

```python
from stel_evo.evolution import evolve_durable
from stel_evo.evolution_checkpoint import checkpoint_summary

# Freeze and preserve the Python configuration, source data and environment.
# initial, boundary, scales and opacity are the original validated objects.
policy = dict(duration_s=3.1e12, initial_step_s=1e12,
              min_step_s=1e11, max_steps=3, screening="none",
              tolerance=1e-5, points=201)
params = dict(configuration_id="hot-control-v1", **policy)

track = evolve_durable(initial, boundary, scales, opacity,
                       checkpoint_dir=persistent_directory, **params)
summary = checkpoint_summary(persistent_directory)

# In a fresh environment, after verifying a backup and re-creating the
# identical input objects (not re-creating initial):
track = evolve_durable(None, boundary, scales, opacity,
                       checkpoint_dir=restored_directory, resume=True,
                       expected_tip=summary["tip_sha256"], **params)
```

The example policy is a small manufactured hot control, not a realistic
stellar track or recommended physical timestep.

- The new outer journal schema 1 wraps the existing state schema unchanged.
  It saves each accepted state (including initial state, full mass-profile
  arrays, isotope fractions, shell diagnostics and energy ledger), original
  end age, next adaptive proposal, accumulated rejected-attempt count, and a
  final status/diagnostic record. Accepted-state history reconstructs the
  entire track and cumulative energy rather than starting again at age zero.
  A rejected attempt is never accepted or substituted for the last real
  state. The common endpoint scheduler can also discard a physically
  integrated trial that would strand a sub-quasi-static remainder; that
  trial is not journaled. A process interruption before the next accepted
  step may repeat that uncommitted step's retries; the committed retry
  count is unchanged.
- The manifest binds exact installed package source/data bytes, Python,
  NumPy and SciPy versions, boundary and scale values, screening, built-in
  opacity kind/parameters, solver controls, original duration and step
  policy, the pinned rate and Be7 digests, and a nonempty caller
  configuration ID. Supply `source_files={"opacity": path, ...}` for
  external opacity implementation/table files and every other external
  physics input (logical key to file path); each file is SHA256-hashed on
  both start and resume. Custom opacity callbacks must include an
  `"opacity"` source file. The caller's configuration ID attests to the
  exact callback and its frozen parameters/closure and other model choices
  that cannot be inferred from a Python callable. External inputs must be
  immutable during a run. Callbacks are **never** deserialized or executed
  from checkpoint content. A relocated input with the same file contents
  is allowed; changed contents/options/code are rejected.
- The directory is an append-only, single-writer journal; numbered JSON
  generations carry SHA256 checksums and previous-generation links. Files
  are flushed and synced before same-directory atomic rename (directory
  metadata synced on POSIX). An interrupted temporary file is ignored, not
  an accepted state. A committed file with an invalid checksum, broken
  chain, gap or incompatible identity causes a hard failure, not silently
  a rollback to an older physical result. Resume the last independently
  verified backup explicitly instead. An advisory OS lock prevents
  concurrent writes; it is released on process exit. Do not manually edit
  entries, run concurrent writers, or depend on a filesystem without
  working atomic rename/locking. The storage medium and its platform
  determine actual power-loss durability; this is not a guarantee that a
  disposable workspace or disk survives deletion.
- `checkpoint_summary` verifies the complete committed chain/state and
  reports last accepted step, age, retry count, status, and tip digest.
  Without a final status record the run is interrupted, not a scientific
  numerical rejection. A final numerical rejection remains rejected on
  resume; a completed run returns the complete track without repeating
  steps. Checkpoint write failures propagate rather than claim success.
  Summary integrity does not check live external source compatibility;
  restart does. SHA256 checks corruption, not malicious modification.

### Verified backup and reference histories

Stop the writer or wait for an accepted checkpoint while it is idle. On
the original filesystem, call `checkpoint_summary` and keep the summary
in an independent location; copy **all** numbered JSON entries to a new
directory on independently persistent storage. Do not copy temporary or
lock files. On the backup, call `checkpoint_summary` again and require
exact equality including its tip digest and accepted-step count before
relying on it. If the source advanced while copying, retry from a
consistent idle copy. Keep the prior verified backup until the next
copy verifies. On a fresh workspace, recreate the pinned environment and
source files and restore from this backup; pass the separately recorded
tip via `expected_tip` to detect truncation even if the remaining chain
itself is intact. Checksums cannot detect deletion of an unknown tail
without that independent expected tip.

Keep the same backup discipline for externally generated reference
histories (e.g. MESA) separately from this internal journal. Freeze exact
reference source release, inlists, network, options, environment, data
sources and build logs; preserve complete accepted outputs, restart
artifacts and their actual reference-code status. Snapshot only closed
files or stop the reference writer; record a manifest of relative paths,
sizes and SHA256 hashes and verify all copies before removing any previous
generation. Retain this manifest and output on a separately persistent
volume; an installed reference executable or scratch history may disappear.
A valid transfer is not proof of matched physics or numerical convergence.

The journal persists every accepted step; barring storage loss, at most
one uncommitted physical step (and its retries) needs repeating. Independent
backup cadence determines exposure to workspace loss. Use a verified
persistent destination and back up after each expensive accepted step or
at a bounded interval consistent with the value of lost work. Current
implementation preserves full per-step profiles (linear disk usage);
size capacity before large runs. No network service is required.

Run the bounded process-interruption verification with the installed package:

```sh
python scripts/verify_evolution_checkpoint.py --output-dir runs/checkpoint-control
```

It exits a child process after the first accepted numerical step (leaving a
torn temporary entry), relocates the verified copy, resumes from a new
directory and compares every accepted serialized state, adaptive ages,
cumulative energy and event/status against an uninterrupted 3-step
manufactured hot control. The report includes exact state parity, ledger
residuals, per-generation write/restore overhead and storage bytes.
This test and the offline corruption/storage-failure regression suite do
not assert M3 scientific validation or a full-star evolution.
