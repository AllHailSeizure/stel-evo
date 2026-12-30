"""Independent analytic and numerical verification of the coupled equations."""
import math

import numpy as np
from stel_evo.microphysics import (
    Composition, IdealGas, ConstantHeating, ElectronScattering, PowerLawOpacity,
    A_RAD_CGS, C_CGS, G_CGS, SIGMA_SB_CGS,
)
from stel_evo.structure import (
    Scales, FixedTemperatureBoundary, GreyBoundary, solve_structure,
)


def manufactured_setup():
    """n=5 radiative solution in cgs; derivation in docs/stellar_structure.md."""
    comp = Composition(.7, .28, .02)
    rho0, T0, eps0 = 1., 1.e7, 1.e4
    P0 = IdealGas(comp).pressure(rho0, T0)
    r0 = math.sqrt(6 * P0 / (4 * math.pi * G_CGS * rho0**2))
    m0 = 4 * math.pi * rho0 * r0**3
    L0 = eps0 * m0
    kappa0 = 16 * math.pi * A_RAD_CGS * C_CGS * r0 * T0**4 / (3 * rho0 * L0)
    theta = 1 / math.sqrt(2)
    R = math.sqrt(3) * r0
    boundary = FixedTemperatureBoundary(R, P0 * theta**6, T0 * theta)
    opacity = PowerLawOpacity(kappa0, rho0, T0, 0., -2.)
    return (comp, boundary, Scales(rho0, T0, eps0), opacity,
            ConstantHeating(eps0), r0, m0, P0, T0, L0, kappa0)


def manufactured_profile(center_fraction=1e-3, tolerance=1e-7, points=1001):
    comp, boundary, scales, opacity, heating, r0, m0, P0, T0, L0, _ = manufactured_setup()
    p = solve_structure(boundary, scales, comp, opacity, heating, points=points,
                        tolerance=tolerance, center_fraction=center_fraction)
    x = p.radius_cm / r0
    theta = (1 + x*x/3)**(-0.5)
    exact = x**3 * theta**3/3
    mask = x >= .02
    errors = {
        "pressure": float(np.max(abs(p.pressure_cgs / (P0 * theta**6) - 1))),
        "temperature": float(np.max(abs(p.temperature_k / (T0 * theta) - 1))),
        "mass": float(np.max(abs(p.mass_g[mask] / (m0 * exact[mask]) - 1))),
        "luminosity": float(np.max(abs(p.luminosity_erg_s[mask] /
                                      (L0 * exact[mask]) - 1))),
        "gradient": float(np.max(abs(p.nabla_rad * 6 - 1))),
    }
    return p, errors


def independent_endpoint(steps, wrong_opacity=False):
    """Separate fixed-grid RK4 in dimensionless x, direct four equations.

    Start at exact x=.01, not with production central/collocation conditions.
    """
    x = .01
    t = (1 + x*x/3)**(-.5)
    m = x**3*t**3/3
    y = np.array([m, t**6, m, t])
    step = (math.sqrt(3) - x) / steps

    def rhs(x, y):
        m, p, L, t = y
        rho = p / t
        kap = 1.0 if wrong_opacity else t**-2
        return np.array([x*x*rho, -6*m*rho/(x*x),
                         x*x*rho, -kap*rho*L/(x*x*t**3)])

    for _ in range(steps):
        a = rhs(x, y)
        b = rhs(x+step/2, y+step*a/2)
        c = rhs(x+step/2, y+step*b/2)
        d = rhs(x+step, y+step*c)
        y += step*(a+2*b+2*c+d)/6
        x += step
    return y


def independent_convective(steps=4096):
    """Independent n=1.5 Lane-Emden profile; adiabatic ideal gas, constant heating."""
    x = .001
    n = 1.5
    theta = 1 - x*x/6 + n*x**4/120
    m = x**3 / 3 - n*x**5/30
    y = np.array([m, theta])
    h = (1.5-x) / steps
    xs, ys = [0., x], [[0., 1.], y.copy()]

    def rhs(x, y):
        m, t = y
        return np.array([x*x*t**1.5, -m/x**2])

    for _ in range(steps):
        a = rhs(x, y)
        b = rhs(x+h/2, y+h*a/2)
        c = rhs(x+h/2, y+h*b/2)
        d = rhs(x+h, y+h*c)
        y += h*(a+2*b+2*c+d)/6
        x += h
        xs.append(x)
        ys.append(y.copy())
    return np.array(xs), np.array(ys)


def convective_profile():
    """Electron-scattering opacity, imposed heating and efficient convection."""
    xref, yref = independent_convective()
    comp = Composition(.7,.28,.02)
    rho0, T0 = 10., 1.e7
    P0 = IdealGas(comp).pressure(rho0, T0)
    r0 = math.sqrt(2.5 * P0 / (4 * math.pi * G_CGS * rho0**2))
    M0 = 4 * math.pi * rho0 * r0**3
    opacity = ElectronScattering()
    # Inverse gradient relation; prescribe central nabla_rad=1.
    from stel_evo.microphysics import LocalState
    k = opacity(LocalState(0, 0, P0, T0, rho0, comp))
    eps0 = 16 * math.pi * A_RAD_CGS * C_CGS * G_CGS * T0**4 / (3 * k * P0)
    theta = yref[-1, 1]
    boundary = FixedTemperatureBoundary(1.5*r0, P0*theta**2.5, T0*theta)
    p = solve_structure(boundary, Scales(rho0,T0,eps0), comp, opacity,
                        ConstantHeating(eps0), tolerance=1e-7, points=1001)
    xr = p.radius_cm/r0
    mr = xr**3*np.interp(xr,xref,np.r_[1/3,yref[1:,0]/xref[1:]**3])
    tr = np.interp(xr,xref,yref[:,1])
    mask = xr>=.02
    errors = {"temperature": float(np.max(abs(p.temperature_k/(T0*tr)-1))),
              "pressure": float(np.max(abs(p.pressure_cgs/(P0*tr**2.5)-1))),
              "mass": float(np.max(abs(p.mass_g[mask]/(M0*mr[mask])-1))),
              "luminosity": float(np.max(abs(p.luminosity_erg_s[mask]/
                                               (eps0*M0*mr[mask])-1)))}
    return p, errors


def grey_profile():
    """Manufactured n=5 setup with tau=10, choosing eps0 to match grey flux."""
    comp,b,s,_,_,r0,m0,P0,T0,_,_ = manufactured_setup()
    R=b.radius_cm
    teff=b.temperature_k / 8**.25
    eps0=4*math.pi*R**2*SIGMA_SB_CGS*teff**4/(m0*math.sqrt(3/8))
    L0=m0*eps0
    kappa0=16*math.pi*A_RAD_CGS*C_CGS*r0*T0**4/(3*s.density_cgs*L0)
    p=solve_structure(GreyBoundary(R,b.pressure_cgs,10),Scales(s.density_cgs,T0,eps0),
                      comp,PowerLawOpacity(kappa0,s.density_cgs,T0,0.,-2.),
                      ConstantHeating(eps0), tolerance=1e-7, points=501)
    x=p.radius_cm/r0
    theta=(1+x*x/3)**(-.5)
    return p, {"temperature": float(np.max(abs(p.temperature_k/(T0*theta)-1))),
               "pressure": float(np.max(abs(p.pressure_cgs/(P0*theta**6)-1))),
               "effective_temperature": abs(p.matching.effective_temperature_k/teff-1)}


def conservation(profile):
    """Independent radial quadratures and finite-difference equation residuals."""
    r=profile.radius_cm
    rho=profile.density_cgs
    P=profile.pressure_cgs
    T=profile.temperature_k
    m=profile.mass_g
    L=profile.luminosity_erg_s
    mass_density=4*math.pi*r*r*rho
    power_density=mass_density*profile.heating_cgs

    def trapz(y):
        return np.sum((y[1:]+y[:-1])*np.diff(r)/2)

    mask=(r>.1*r[-1]) & (r<.99*r[-1])
    dp=np.gradient(P,r,edge_order=2)[mask]
    dt=np.gradient(T,r,edge_order=2)[mask]
    dh=-G_CGS*m[mask]*rho[mask]/r[mask]**2
    rad=-3*profile.opacity_cgs[mask]*rho[mask]*L[mask]/(
        16*math.pi*A_RAD_CGS*C_CGS*r[mask]**2*T[mask]**3)
    ad=.4*T[mask]/P[mask]*dh
    dtemp=np.maximum(rad,ad)
    return {"mass_integral": float(abs(trapz(mass_density)/m[-1]-1)),
            "energy_integral": float(abs(trapz(power_density)/L[-1]-1)),
            "hydrostatic": float(np.max(abs(dp/dh-1))),
            "transport": float(np.max(abs(dt/dtemp-1)))}


def measure():
    report={"manufactured":[],"independent":[]}
    for x,tol,points in [(1e-2,1e-5,201),(1e-3,1e-5,501),(1e-3,1e-7,1001),
                         (1e-4,1e-8,2001)]:
        p, errors = manufactured_profile(x,tol,points)
        report["manufactured"].append({"cutoff":x,"tolerance":tol,"points":points,
                                       "errors":errors,"conservation":conservation(p),
                                       "nodes":p.solver_nodes,"rms_residual":p.max_rms_residual})
    last=report["manufactured"][-1]
    assert max(last["errors"].values()) <= 1e-4
    assert last["conservation"]["mass_integral"]<=1e-4
    assert last["conservation"]["energy_integral"]<=1e-4
    assert last["conservation"]["hydrostatic"]<=1e-3
    assert last["conservation"]["transport"]<=1e-3
    assert max(last["errors"].values())<max(report["manufactured"][0]["errors"].values())
    exact=np.array([math.sqrt(3/8), .125, math.sqrt(3/8), 1/math.sqrt(2)])
    for steps in (64,128,256,512):
        y=independent_endpoint(steps)
        report["independent"].append({"steps":steps,"max_relative_error":float(np.max(abs(y/exact-1)))})
    assert report["independent"][-1]["max_relative_error"]<=1e-6
    wrong=independent_endpoint(512,True)
    report["wrong_opacity_temperature_relative_error"]=float(abs(wrong[3]/exact[3]-1))
    assert report["wrong_opacity_temperature_relative_error"]>.05
    p, errors=convective_profile()
    report["convective"]={"errors":errors,"conservation":conservation(p),
                          "min_nabla_rad":float(p.nabla_rad.min())}
    assert np.all(p.convective)
    assert max(errors.values())<=1e-4
    p,errors=grey_profile()
    report["grey"]={"errors":errors,"matching_temperature_k":p.matching.temperature_k,
                    "effective_temperature_k":p.matching.effective_temperature_k}
    assert max(errors.values())<=1e-4
    return report


if __name__ == "__main__":
    import json
    print(json.dumps(measure(), indent=2, allow_nan=False))

