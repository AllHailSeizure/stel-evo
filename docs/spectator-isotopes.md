# Explicit local spectator isotope inventory (M3 research)

This is a reduced fixed-reservoir control, not a new full-star EOS, stellar
evolution route or demonstration that spectator reactions are negligible.
The existing 16-isotope reaction graph remains unchanged.

For a declared spectator with baryon number A, charge Z, baryonic fraction X,
and explicit neutral atomic mass excess, Y = X/A. Active X plus spectator X
must sum to one. The caller supplies the isotope name, A, Z, mass excess in
MeV, fraction and provenance; duplicate nuclides, including aliases of active
nuclides, are not admitted. Spectator abundances never change in the local
reaction integrator. All ions nevertheless contribute to charge neutrality
(sum ZY), the fully ionized particle count (sum (Z+1)Y) and the classical
Debye factor (sum (Z+Z²)Y), and to the electron density used by capture rates
and isotope Thomson scattering and classical free-free absorption (sum Z²Y). Reaction heat and nuclear rest-mass changes
come only from the active network, not the conserved spectator inventory.

The frozen FreeEOS mapping includes explicitly supported spectator elements
in its atomic reference mass factor and element number abundances. Positive
unsupported spectators are rejected, even at trace abundance. MESA isotope
fractions are baryonic: this FreeEOS-specific conversion must not be applied
to MESA. The default coupled-evolution route still rejects spectators. The separate
opt-in uniform-reservoir experiment (see [reduced track control](uniform-spectator-track.md))
adds fixed-composition shell/mixing/remap and checkpoint support with a matched
independent reduced track. No existing burning, opacity or EOS domain is
broadened.

Tests use a manufactured mixture (X_H=.70, X_He=.27, X_C=.003, X_N=.001,
X_O=.006, X_Ne=.01, X_Fe=.01), not GS98, plus a separate Be7-seeded variant.
Ne20, Fe56 and K39 mass excesses come from MESA 26.4.1
(`c8c202662922a22b3efefa824473ad615c623afd`,
`chem/data/isotopes.data`, SHA256
`ad316d1c59e8921ccea58e9c504ebe633436de046270b87ef4008bd8d758ae83`).
The tests independently sum charge, particle and Debye moments, compare all
network fluxes to a loop implementation with the same verified rate
coefficients, and compare local BDF integration against Radau at 30 MK,
10 g/cm³ for 10¹³ s, with and without candidate weak screening. The
tabulated-capture test uses a manufactured log-linear reference, not
observational data. No complete MESA or full stellar track has been
generated; #13, #14, #16, #17 and #18 remain scientific gates.
