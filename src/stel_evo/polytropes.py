"""Newtonian spherical polytropes; static equilibrium, not evolution."""
from dataclasses import dataclass
import math
import numpy as np
from scipy.integrate import solve_ivp

G_CGS = 6.67430e-8  # CODATA 2018, cm^3 g^-1 s^-2


@dataclass(frozen=True)
class LaneEmden:
    n: float
    xi: np.ndarray
    theta: np.ndarray
    mu: np.ndarray
    status: str


def solve(n: float, *, cutoff: float = 10., points: int = 401,
          rtol: float = 1e-10, center: float = 1e-4) -> LaneEmden:
    """Integrate theta and dimensionless enclosed mass mu=-xi² theta'."""
    if not all(map(math.isfinite, (n, cutoff, rtol, center))) or not (
        0 <= n <= 5 and 0 < center <= .01 and center < cutoff
        and 0 < rtol < 1 and isinstance(points, int) and points >= 2
    ):
        raise ValueError("invalid Lane-Emden configuration")

    def series(x):
        return 1-x*x/6+n*x**4/120, x**3/3-n*x**5/30

    def rhs(x, y):
        theta, mu = y
        # Mathematical continuation only within root-bracketing stages.
        source = 1. if n == 0 else math.copysign(abs(theta)**n, theta)
        return [-mu/x**2, x*x*source]

    def surface(x, y):
        return y[0]
    surface.terminal = True
    surface.direction = -1

    sol = solve_ivp(rhs, (center, cutoff), series(center), method="DOP853",
                    rtol=rtol, atol=rtol*.01, events=surface, dense_output=True,
                    max_step=.2)
    if not sol.success:
        raise RuntimeError(sol.message)
    root = bool(sol.t_events[0].size)
    if root and n == 5:
        raise RuntimeError("spurious surface in infinite-radius n=5 model")
    end = float(sol.t[-1])
    x = np.linspace(0, end, points)
    y = np.empty((2, points))
    inner = x < center
    y[:, inner] = series(x[inner])
    y[:, ~inner] = sol.sol(x[~inner])
    if root:
        y[0, -1] = 0.
    if not np.isfinite(y).all() or (y < 0).any():
        raise RuntimeError("unphysical profile")
    return LaneEmden(n, x, y[0], y[1], "surface" if root else "truncated")


@dataclass(frozen=True)
class PhysicalProfile:
    radius_cm: np.ndarray
    mass_g: np.ndarray
    density_cgs: np.ndarray
    pressure_cgs: np.ndarray
    gravity_cgs: np.ndarray


def physical_profile(result: LaneEmden, K: float, rho_c: float) -> PhysicalProfile:
    """Scale a finite n>0 polytrope by K and central density (cgs).
    n=3 mass alone is degenerate: central density must be specified.
    """
    n = result.n
    if result.status != "surface" or not 0 < n < 5:
        raise ValueError("finite-radius n>0 solution required")
    if not all(math.isfinite(v) and v > 0 for v in (K, rho_c)):
        raise ValueError("K and central density must be positive finite")
    try:
        a = math.sqrt((n+1)*K*rho_c**(1/n-1)/(4*math.pi*G_CGS))
        r = a*result.xi
        mass = 4*math.pi*a**3*rho_c*result.mu
        rho = rho_c*result.theta**n
        p = K*rho**(1+1/n)
        g = np.divide(G_CGS*mass, r*r, out=np.zeros_like(r), where=r>0)
    except (OverflowError, ZeroDivisionError) as exc:
        raise ValueError("unrepresentable physical scale") from exc
    if not all(np.isfinite(v).all() for v in (r,mass,rho,p,g)) or a <= 0:
        raise ValueError("unrepresentable physical profile")
    return PhysicalProfile(r,mass,rho,p,g)
