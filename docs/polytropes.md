# Static polytropic structure

This module solves Newtonian spherical hydrostatic equilibrium, not stellar evolution.
With central density rho_c and P=K rho^(1+1/n), use
a²=(n+1) K rho_c^(1/n−1)/(4πG), r=a xi, rho=rho_c theta^n,
m=4π a³ rho_c mu. Then theta'=-mu/xi² and mu'=xi² theta^n.
At the regular center theta=1, mu=0; use the central series through theta's fourth and mu's fifth order. The first downward zero of theta defines the surface.
The numerical extension of theta^n to negative values is signed solely for intermediate root-bracketing evaluations. It is never interpreted as a density.
For n=0 use the dimensionless constant-density limit; n=5 has no finite surface. A cutoff without a root is marked truncated. All physical scaling uses positive finite K and rho_c; n=3 mass alone cannot specify rho_c.

The gravitational constant is CODATA 2018 G=6.67430e-8 cgs (https://physics.nist.gov/cgi-bin/cuu/Value?bg).
The closed-form Lane–Emden cases follow directly by substitution in the equations above: n=0 theta=1−xi²/6, n=1 theta=sin(xi)/xi, n=5 theta=(1+xi²/3)^(-1/2).
The independent reference integrates the second-order formulation theta''=-2theta'/xi−theta^n via classical fixed-step RK4 and linear surface interpolation; it does not call SciPy or the production solver. Its refinement limits the measurable cross-code discrepancy, so agreement below its numerical uncertainty is not an accuracy claim. MESA is a future cross-code reference, not used for these analytic tests.

After installing the package, run the offline benchmark from outside the source checkout:

    python /path/to/stel-evo/scripts/verify_polytropes.py --plot /path/to/profile.svg

This prints the full measured report and optionally generates an SVG with the independent reference samples superimposed on solver profiles. No generated data are committed. For verification reproduce the pinned source revision and record Python/NumPy/SciPy versions. The cases and acceptance thresholds were frozen in issue #1 before implementation.

No energy equation, temperature, opacity, reactions, convection, time evolution, realistic EOS, atmosphere, collapse or observable is represented in this model.
