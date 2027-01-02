"""Fixed-composition, prescribed-heating, spherical stellar structure.

Solve the four coupled Newtonian equations in radius, matching at a specified
finite outer radius. This is a truncated hydrostatic model, not a free-surface
or fixed-mass evolutionary solver. All public inputs/outputs use cgs units.
"""
from dataclasses import dataclass
import math
from typing import Callable

import numpy as np
from scipy.integrate import solve_bvp
from scipy.interpolate import PchipInterpolator

from .microphysics import (A_RAD_CGS, C_CGS, G_CGS, SIGMA_SB_CGS, K_B_CGS, M_U_CGS,
                           Composition, IdealGas, LocalState, ConstantOpacity,
                           ConstantHeating, positive, nonnegative)
from .transport import radiative_gradient, efficient_transport


LEGACY_EOS_CONSTANTS_ID = "stel-evo-cgs-legacy-v1"
GREY_CGS_2022_CONSTANTS_ID = "stel-grey-cgs-2022-v1"
_NIST_2022_M_U_CGS = 1.66053906892e-24


def _fixed_radius_constants(constants_id):
    if constants_id == LEGACY_EOS_CONSTANTS_ID:
        atomic_mass = M_U_CGS
    elif constants_id == GREY_CGS_2022_CONSTANTS_ID:
        atomic_mass = _NIST_2022_M_U_CGS
    else:
        raise ValueError("unsupported fixed-radius EOS constants identity")
    return {"k_B":K_B_CGS,"m_u":atomic_mass,"G":G_CGS,"c":C_CGS,
            "sigma_SB":SIGMA_SB_CGS}


class _Grey2022Gas(IdealGas):
    # Only the opt-in fixed-radius manufactured solver creates this EOS.
    # Do not change IdealGas/M_U_CGS or the mass-coordinate/burning engines.
    @property
    def gas_constant(self):
        return K_B_CGS/(self.composition.mu*_NIST_2022_M_U_CGS)


class StructureError(RuntimeError):
    """The prescribed structure problem did not produce a valid solution."""


def grey_temperature(effective_temperature_k, tau):
    """Eddington grey relation; tau is inward Rosseland optical depth."""
    t = positive(effective_temperature_k, "effective temperature")
    tau = nonnegative(tau, "optical depth")
    return positive(t * (0.75 * (tau + 2 / 3)) ** 0.25, "matching temperature")


@dataclass(frozen=True)
class FixedTemperatureBoundary:
    radius_cm: float
    pressure_cgs: float
    temperature_k: float

    def __post_init__(self):
        for name in ("radius_cm", "pressure_cgs", "temperature_k"):
            object.__setattr__(self, name, positive(getattr(self, name), name))


@dataclass(frozen=True)
class GreyBoundary:
    """Prescribed match radius, pressure and optical depth.

    T_match is fixed self-consistently by L/(4 pi R^2) under the Eddington grey
    plane-parallel approximation. The input pressure is NOT an atmosphere
    solution. R is the reference radius for the bolometric flux.
    """
    radius_cm: float
    pressure_cgs: float
    tau: float

    def __post_init__(self):
        for name in ("radius_cm", "pressure_cgs"):
            object.__setattr__(self, name, positive(getattr(self, name), name))
        object.__setattr__(self, "tau", nonnegative(self.tau, "tau"))


@dataclass(frozen=True)
class Scales:
    """Numerical normalization and central starting guesses, NOT fixed inputs."""
    density_cgs: float
    temperature_k: float
    heating_cgs: float

    def __post_init__(self):
        for name in ("density_cgs", "temperature_k", "heating_cgs"):
            object.__setattr__(self, name, positive(getattr(self, name), name))


@dataclass(frozen=True)
class StructureGuess:
    """Physical arrays for the *initial iterate*, not an accepted profile.

    Strict ordered radius and mass with regular center; positive P/T,
    nonnegative nondecreasing L. Coverage of the solver's center cutoff
    and exact matching radius are checked when the guess is used.
    """
    radius_cm: np.ndarray
    mass_g: np.ndarray
    pressure_cgs: np.ndarray
    temperature_k: np.ndarray
    luminosity_erg_s: np.ndarray

    def __post_init__(self):
        names=("radius_cm","mass_g","pressure_cgs","temperature_k","luminosity_erg_s")
        size=np.asarray(self.radius_cm).size
        for name in names:
            raw=np.asarray(getattr(self,name))
            if raw.dtype.kind not in "fiu" or raw.shape!=(size,) or size<3:
                raise ValueError("initial guess needs matching 1D numeric arrays")
            values=np.array(raw,dtype=float,copy=True)
            if not np.all(np.isfinite(values)):
                raise ValueError("initial guess contains nonfinite state")
            values.setflags(write=False)
            object.__setattr__(self,name,values)
        r,m,P,T,L=(getattr(self,name) for name in names)
        if (r[0]!=0 or m[0]!=0 or L[0]!=0 or np.any(np.diff(r)<=0)
                or np.any(np.diff(m)<=0) or np.any(P<=0) or np.any(T<=0)
                or np.any(np.diff(L)<0)):
            raise ValueError("initial guess needs a regular positive physical profile")


def _seed_from_guess(guess,mesh,R,M0,L0,P0,T0):
    if not isinstance(guess,StructureGuess):
        raise TypeError("initial_guess must be a StructureGuess")
    x=guess.radius_cm[1:]/R
    if guess.radius_cm[-1]!=R or x[0]>mesh[0]:
        raise ValueError("initial guess must cover center cutoff and exact matching radius")
    try:
        with np.errstate(over="raise",invalid="raise",divide="raise"):
            q=guess.mass_g[1:]/(M0*x**3)
            h=guess.luminosity_erg_s[1:]/(L0*x**3)
            fields=(np.log(q),h,np.log(guess.pressure_cgs[1:]/P0),
                    np.log(guess.temperature_k[1:]/T0))
            values=np.array([PchipInterpolator(x,v,extrapolate=False)(mesh) for v in fields])
    except (ValueError,FloatingPointError) as exc:
        raise ValueError("invalid dimensionless initial guess") from exc
    if not np.all(np.isfinite(values)) or np.any(values[1]<0):
        raise ValueError("nonphysical interpolated initial guess")
    return values


def _center_departures(values, e):
    logq, h, lp, lt = values
    rho = np.exp(lp - lt)
    # Use expm1 for an accurate seed departure when q approaches rho/3.
    u = rho / 3 * np.expm1(logq - (lp - lt - math.log(3)))
    return np.vstack((u, h - e * rho / 3, lp, lt))


def _original_coordinates(values, e, derivatives=None):
    u, v, lp, lt = values
    rho = np.exp(lp - lt)
    q = u + rho / 3
    h = v + e * rho / 3
    original = np.vstack((np.log(q), h, lp, lt))
    if derivatives is None:
        return original
    du, dv, dlp, dlt = derivatives
    drho = rho * (dlp - dlt)
    return original, np.vstack(((du + drho / 3) / q,
                                dv + e * drho / 3, dlp, dlt))


def _interval_components(spline, nodes, rhs, order, *, e=None):
    # Independent quadrature on every interval, normalized by interval width.
    z, w = np.polynomial.legendre.leggauss(order)
    left, right = nodes[:-1], nodes[1:]
    x = (left[:, None] + (right-left)[:, None] * ((z+1)/2)).ravel()
    y, dy = spline(x), spline(x, 1)
    if e is not None:
        y, dy = _original_coordinates(y, e, dy)
    f = rhs(x, y)
    residual = ((dy-f)/(1+np.abs(f)))**2
    components = np.sqrt(residual.reshape(4, -1, order) @ (w/2)).T
    if not np.all(np.isfinite(components)):
        raise StructureError("nonfinite independent residual")
    return components


def _original_interval_rms(spline, nodes, original_rhs, e, order):
    return float(np.max(np.linalg.norm(_interval_components(
        spline, nodes, original_rhs, order, e=e), axis=1)))


_DUAL_MAX_CALLS = 8


class _DualMetricError(StructureError):
    def __init__(self, message, diagnostics):
        super().__init__(message)
        self.diagnostics = tuple(diagnostics)


def _dual_mesh(nodes, metrics, tolerance, max_nodes):
    marked = np.any(np.array(metrics) > tolerance, axis=0)
    if not np.any(marked):
        raise StructureError("dual refinement has no marked interval")
    midpoint = nodes[:-1][marked] + np.diff(nodes)[marked]/2
    if np.any(midpoint <= nodes[:-1][marked]) or np.any(midpoint >= nodes[1:][marked]):
        raise StructureError("dual refinement midpoint cannot advance")
    if len(nodes)+len(midpoint)>max_nodes:
        raise StructureError("dual refinement exceeds maximum mesh nodes")
    return np.sort(np.r_[nodes, midpoint])


def _dual_metric_collocation(fun, bc, transformed_fun, transformed_bc,
                             mesh, seed, e, tolerance, max_nodes):
    diagnostics = []
    for call in range(_DUAL_MAX_CALLS):
        try:
            result = solve_bvp(transformed_fun, transformed_bc, mesh, seed,
                               tol=tolerance, max_nodes=max_nodes, bc_tol=tolerance)
            nodes = result.x
            native = result.rms_residuals
            row = {"call":call+1,"status":int(result.status),
                   "success":bool(result.success),"message":str(result.message),
                   "iterations":int(result.niter),"nodes":nodes.tolist(),
                   "native_rms":native.tolist()}
            diagnostics.append(row)
            if (len(nodes)>max_nodes or not np.all(np.isfinite(nodes))
                    or not np.all(np.diff(nodes)>0)
                    or nodes[0]!=mesh[0] or nodes[-1]!=mesh[-1]
                    or not np.all(np.isfinite(native))):
                raise StructureError(f"transformed BVP failed or invalid: {result.message}")
            native_ok = result.success and np.max(native)<=tolerance
            endpoints = _original_coordinates(result.y[:, [0,-1]], e)
            original_bcr = float(np.max(np.abs(bc(endpoints[:,0],endpoints[:,1]))))
            bcr = float(np.max(np.abs(transformed_bc(result.y[:,0],result.y[:,-1]))))
            row.update(original_boundary_residual=original_bcr,boundary_residual=bcr)
            boundary_ok = all(math.isfinite(r) and r<=tolerance for r in (original_bcr,bcr))
            norms = []
            original_max = []
            for name,rhs,ee in (("original", fun, e),("transformed", transformed_fun, None)):
                for order in (8,16):
                    components = _interval_components(result.sol,nodes,rhs,order,e=ee)
                    vector = np.linalg.norm(components,axis=1)
                    worst = int(np.argmax(vector))
                    row[f"{name}_{order}"] = {
                        "component_rms":components.tolist(),"vector_rms":vector.tolist(),
                        "worst_interval":nodes[worst:worst+2].tolist(),
                        "worst_components":components[worst].tolist(),
                        "maximum":float(vector[worst])}
                    norms.append(vector)
                    if name=="original":
                        original_max.append(float(vector[worst]))
            # Diagnose a finite rejected spline but do not adapt or accept it.
            if not native_ok:
                raise StructureError(f"transformed BVP failed or invalid: {result.message}")
            if not boundary_ok:
                raise StructureError("dual boundary residual gate failed")
            if all(float(np.max(v))<=tolerance for v in norms):
                return result,tuple(original_max),original_bcr,tuple(diagnostics)
            if call+1==_DUAL_MAX_CALLS:
                raise StructureError("dual refinement call budget exhausted")
            mesh = _dual_mesh(nodes,norms,tolerance,max_nodes)
            row["next_mesh_nodes"] = len(mesh)
            seed = result.sol(mesh)
            if not np.all(np.isfinite(seed)):
                raise StructureError("nonfinite dual refinement seed")
        except (ValueError, FloatingPointError, OverflowError, StructureError) as exc:
            raise _DualMetricError(str(exc),diagnostics) from exc
    raise AssertionError("unreachable dual refinement state")


@dataclass(frozen=True)
class MatchingState:
    radius_cm: float
    mass_g: float
    pressure_cgs: float
    temperature_k: float
    effective_temperature_k: float
    gravity_cgs: float
    luminosity_erg_s: float
    composition: Composition
    tau: float | None
    eos_constants_id: str = LEGACY_EOS_CONSTANTS_ID

    @property
    def constants_cgs(self):
        return _fixed_radius_constants(self.eos_constants_id)


@dataclass(frozen=True)
class StructureProfile:
    radius_cm: np.ndarray
    mass_g: np.ndarray
    pressure_cgs: np.ndarray
    temperature_k: np.ndarray
    luminosity_erg_s: np.ndarray
    density_cgs: np.ndarray
    opacity_cgs: np.ndarray
    heating_cgs: np.ndarray
    nabla_rad: np.ndarray
    nabla: np.ndarray
    convective: np.ndarray
    radiative_fraction: np.ndarray
    composition: Composition
    matching: MatchingState
    solver_nodes: int
    max_rms_residual: float
    boundary_residual: float
    center_fraction: float
    original_coordinate_rms: tuple[float, float] | None = None
    original_boundary_residual: float | None = None
    dual_metric_diagnostics: tuple | None = None


def solve_structure(
    boundary: FixedTemperatureBoundary | GreyBoundary,
    scales: Scales,
    composition: Composition,
    opacity: Callable[[LocalState], float],
    heating: Callable[[LocalState], float],
    *, points: int = 501, mesh_points: int = 64, tolerance: float = 1e-7,
    center_fraction: float = 1e-3, max_nodes: int = 10000,
    initial_guess: StructureGuess | None = None,
    eos_constants_id: str = LEGACY_EOS_CONSTANTS_ID,
    center_departure_coordinates: bool = False,
) -> StructureProfile:
    """Solve a regular-center BVP with a prescribed finite-radius boundary.

    Unknown central pressure and temperature are selected by collocation.
    The EOS is gas-pressure only. Opacity and net deposition (nonnegative
    erg/g/s) receive local radius, enclosed mass, pressure, T and density.
    Composition is homogeneous and fixed. No nuclear burning or age evolution.
    A regular expansion is enforced at a finite central cutoff; refine it
    separately from collocation tolerance. Failing solves raise StructureError.
    An optional physical StructureGuess only seeds the same collocation
    solve; all residual and output checks still apply. The optional named
    2022 gas-constant identity is restricted to explicit manufactured
    grey-boundary constant opacity/heating controls; legacy defaults and
    mass-coordinate/evolution engines remain unchanged. Explicit opt-in
    center-departure coordinates for the manufactured path preserve the
    equations and additionally qualify original-coordinate residuals.
    """
    if not isinstance(boundary, (FixedTemperatureBoundary, GreyBoundary)):
        raise TypeError("unsupported boundary")
    for n, lo, name in ((points, 3, "points"), (mesh_points, 8, "mesh_points"),
                        (max_nodes, mesh_points, "max_nodes")):
        if not isinstance(n, int) or isinstance(n, bool) or n < lo:
            raise ValueError(f"{name} must be an integer >= {lo}")
    tolerance = positive(tolerance, "tolerance")
    x0 = positive(center_fraction, "center fraction")
    if not 1e-7 <= x0 <= 0.01 or not 1e-10 <= tolerance <= .01:
        raise ValueError("center fraction must be in [1e-7, .01], tolerance in [1e-10, .01]")

    _fixed_radius_constants(eos_constants_id)
    if eos_constants_id == GREY_CGS_2022_CONSTANTS_ID:
        if (type(boundary) is not GreyBoundary or type(opacity) is not ConstantOpacity
                or type(heating) is not ConstantHeating):
            raise ValueError("2022 constants require manufactured grey constant opacity/heating")
        eos = _Grey2022Gas(composition)
    else:
        eos = IdealGas(composition)
    if type(center_departure_coordinates) is not bool:
        raise TypeError("center_departure_coordinates must be a bool")
    if center_departure_coordinates and eos_constants_id != GREY_CGS_2022_CONSTANTS_ID:
        raise ValueError("center-departure coordinates require opt-in manufactured EOS")
    R = boundary.radius_cm
    rho0, T0, eps0 = scales.density_cgs, scales.temperature_k, scales.heating_cgs
    P0 = eos.pressure(rho0, T0)
    M0 = positive(4 * math.pi * rho0 * R**3, "mass scale")
    L0 = positive(M0 * eps0, "luminosity scale")
    # For x=r/R, q=m/(M0*x^3), h=L/(L0*x^3).
    # Logs ensure q,P,T stay positive during Newton iterations. The signed h
    # coordinate admits zero heating and trial Newton iterates; negative final
    # luminosity is not accepted. No clipping of states/gradients is performed.
    grav = positive(G_CGS * M0 * rho0 / (R * P0), "gravity scale")
    rad = positive(3 * rho0 * L0 / (16 * math.pi * A_RAD_CGS * C_CGS *
                                    R * T0**4), "diffusion scale")
    grey = isinstance(boundary, GreyBoundary)
    bp = math.log(boundary.pressure_cgs / P0)
    if grey:
        grey_factor = positive(0.75 * (boundary.tau + 2 / 3) * L0 /
                               (4 * math.pi * R**2 * SIGMA_SB_CGS * T0**4),
                               "grey boundary scale")
        bt = 0.25 * math.log(grey_factor / 3)
    else:
        bt = math.log(boundary.temperature_k / T0)

    def local(x, q, p, t):
        p_cgs, t_k = float(p * P0), float(t * T0)
        return LocalState(float(x * R), float(q * x**3 * M0), p_cgs, t_k,
                          eos.density(p_cgs, t_k), composition)

    def fun(x, y):
        q, h, p, t = np.exp(y[0]), y[1], np.exp(y[2]), np.exp(y[3])
        states = [local(xi, qi, pi, ti) for xi, qi, pi, ti in zip(x, q, p, t)]
        rho = np.array([s.density_cgs / rho0 for s in states])
        eps = np.array([nonnegative(heating(s), "heating") / eps0 for s in states])
        kap = np.array([positive(opacity(s), "opacity") for s in states])
        dlp = -grav * x * q * rho / p
        dlt_rad = -rad * x * kap * rho * h / t**4
        # max of the negative log-temperature derivatives is equivalent to
        # min(nabla_rad,nabla_ad) for a positive enclosed mass.
        return np.vstack(((rho / q - 3) / x,
                          (rho * eps - 3 * h) / x,
                          dlp, np.maximum(dlt_rad, eos.nabla_ad * dlp)))

    def bc(ya, yb):
        qa, pa, ta = math.exp(ya[0]), math.exp(ya[2]), math.exp(ya[3])
        s = local(x0, qa, pa, ta)
        density = s.density_cgs / rho0
        epsilon = nonnegative(heating(s), "heating") / eps0
        # Leading regular-center relations (errors O(x0^2)).
        temp_residual = (math.exp(4 * yb[3]) - grey_factor * yb[1]
                         if grey else yb[3] - bt)
        return np.array([math.log(3 * qa / density),
                         ya[1] - density * epsilon / 3,
                         yb[2] - bp, temp_residual])

    mesh = np.unique(np.r_[np.geomspace(x0, .05, mesh_points // 2),
                           np.linspace(.05, 1., mesh_points - mesh_points // 2 + 1)])
    if initial_guess is None:
        p_guess, t_guess = bp * mesh**2, bt * mesh**2
        rho_guess = np.exp(p_guess - t_guess)
        # Central scaled density and heating supply a regular starting guess.
        q_guess = rho_guess / 3
        h_guess = np.array([rho * nonnegative(heating(local(xi, qi, math.exp(lp),
                                                            math.exp(lt))), "heating")
                            / (3 * eps0)
                            for xi, qi, rho, lp, lt in zip(mesh, q_guess, rho_guess,
                                                           p_guess, t_guess)])
        y_guess = np.vstack((np.log(q_guess), h_guess, p_guess, t_guess))
    else:
        y_guess = _seed_from_guess(initial_guess,mesh,R,M0,L0,P0,T0)
    original_rms = original_bcr = dual_diagnostics = None
    solver_fun, solver_bc = fun, bc
    if center_departure_coordinates:
        e = heating.epsilon_cgs / eps0

        def departure_fun(x, y):
            u, v, lp, lt = y
            rho = np.exp(lp-lt)
            q, h = u+rho/3, v+e*rho/3
            p, t = np.exp(lp), np.exp(lt)
            dlp = -grav*x*q*rho/p
            dlt_rad = -rad*x*opacity.kappa_cgs*rho*h/t**4
            dlt = np.maximum(dlt_rad, eos.nabla_ad*dlp)
            drho = rho*(dlp-dlt)
            return np.vstack((-3*u/x-drho/3, -3*v/x-e*drho/3, dlp, dlt))

        def departure_bc(ya, yb):
            # Same zero regular-center constraints and outer relations.
            h = yb[1] + e*math.exp(yb[2]-yb[3])/3
            return np.array([ya[0], ya[1], yb[2]-bp,
                             math.exp(4*yb[3])-grey_factor*h])

        solver_fun, solver_bc = departure_fun, departure_bc
        y_guess = _center_departures(y_guess, e)
    try:
        with np.errstate(over="raise", invalid="raise", divide="raise"):
            if center_departure_coordinates:
                result,original_rms,original_bcr,dual_diagnostics = _dual_metric_collocation(
                    fun,bc,solver_fun,solver_bc,mesh,y_guess,e,tolerance,max_nodes)
            else:
                result = solve_bvp(solver_fun, solver_bc, mesh, y_guess, tol=tolerance,
                                   max_nodes=max_nodes, bc_tol=tolerance)
        if not result.success:
            raise StructureError(f"structure BVP failed: {result.message}")
        rms = float(np.max(result.rms_residuals))
        bcr = float(np.max(np.abs(solver_bc(result.y[:, 0], result.y[:, -1]))))
        if not (math.isfinite(rms) and math.isfinite(bcr) and
                rms <= tolerance and bcr <= tolerance):
            raise StructureError("structure solver did not meet residual tolerances")
        x = np.r_[0., np.linspace(x0, 1., points - 1)]
        values = result.sol(x[1:])
        if center_departure_coordinates:
            values = _original_coordinates(values, e)
        slope = fun(x[1:2], values[:, :1])[:, 0]
        # Extrapolate the smooth pressure and temperature to the true center
        # using their even-in-r leading expansion. m=L=0 exactly at r=0.
        c_logp = values[2, 0] - 0.5 * x0 * slope[2]
        c_logt = values[3, 0] - 0.5 * x0 * slope[3]
        q = np.exp(values[0])
        mass = np.r_[0., M0 * x[1:]**3 * q]
        lum = np.r_[0., L0 * x[1:]**3 * values[1]]
        pressure = P0 * np.exp(np.r_[c_logp, values[2]])
        temp = T0 * np.exp(np.r_[c_logt, values[3]])
        radius = R * x
        if not all(np.all(np.isfinite(a)) for a in (mass, lum, pressure, temp)):
            raise StructureError("nonfinite output")
        if (np.any(mass[1:] <= 0) or np.any(lum < 0) or
                np.any(np.diff(mass) <= 0) or np.any(pressure <= 0) or
                np.any(temp <= 0)):
            raise StructureError("nonphysical final state")
        # Net deposition is nonnegative; any significant decrease in L is
        # a numerical failure, including at the matching boundary.
        if np.any(np.diff(lum) < -tolerance * max(1., float(lum[-1]))):
            raise StructureError("luminosity decreases with positive heating")
        states = [LocalState(float(r), float(m), float(p), float(t),
                            eos.density(p, t), composition)
                  for r, m, p, t in zip(radius, mass, pressure, temp)]
        density = np.array([s.density_cgs for s in states])
        kappa = np.array([positive(opacity(s), "opacity") for s in states])
        epsilon = np.array([nonnegative(heating(s), "heating") for s in states])
        lm = np.r_[epsilon[0], lum[1:] / mass[1:]]
        n_rad = np.array([radiative_gradient(p, t, l, k)
                          for p, t, l, k in zip(pressure, temp, lm, kappa)])
        transport = [efficient_transport(n, eos.nabla_ad) for n in n_rad]
        if grey and lum[-1] <= 0:
            raise StructureError("grey boundary requires positive emergent luminosity")
        teff = (lum[-1] / (4 * math.pi * R**2 * SIGMA_SB_CGS))**0.25
        if grey and abs(temp[-1] / grey_temperature(teff, boundary.tau) - 1) > tolerance:
            raise StructureError("grey match does not meet relative temperature tolerance")
        matching = MatchingState(R, float(mass[-1]), float(pressure[-1]),
                                 float(temp[-1]), float(teff),
                                 float(G_CGS * mass[-1] / R**2),
                                 float(lum[-1]), composition,
                                 boundary.tau if grey else None,eos_constants_id)
        return StructureProfile(radius, mass, pressure, temp, lum, density, kappa,
                                epsilon, n_rad, np.array([s.nabla for s in transport]),
                                np.array([s.convective for s in transport]),
                                np.array([s.radiative_fraction for s in transport]),
                                composition, matching, len(result.x), rms, bcr, x0, original_rms, original_bcr, dual_diagnostics)
    except (ValueError, OverflowError, FloatingPointError, ZeroDivisionError) as exc:
        raise StructureError(f"invalid structure solve: {exc}") from exc

