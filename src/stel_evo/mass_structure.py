"""Fixed baryonic mass hydrostatic reference, separate from M2 radius BVP.

Fully ionized ideal gas, gas plus thermal radiation, or opt-in bounded
research gas-only Fermi EOS; efficient Schwarzschild transport. Pressure and
temperature (or grey tau) are specified at a finite matching surface.
This is not a calibrated stellar atmosphere or realistic stellar model.
"""
from dataclasses import dataclass
import math
from typing import Callable

import numpy as np
from scipy.integrate import solve_bvp
from scipy.interpolate import PPoly

from .microphysics import (A_RAD_CGS, C_CGS, G_CGS, K_B_CGS, M_U_CGS,
                           SIGMA_SB_CGS, SIGMA_T_CGS, Composition, positive,
                           nonnegative)
from .structure import Scales, StructureError, grey_temperature
from .hydrogen import Abundances
from .stellar_eos import validate_eos, gas_radiation_density, adiabatic_gradient, specific_internal_energy
from .fully_ionized_reference import evaluate_hot_fermi


@dataclass(frozen=True)
class MassBoundary:
    mass_g: float
    pressure_cgs: float
    temperature_k: float | None = None
    tau: float | None = None

    def __post_init__(self):
        for n in ("mass_g", "pressure_cgs"):
            object.__setattr__(self,n,positive(getattr(self,n),n))
        if (self.temperature_k is None)==(self.tau is None):
            raise ValueError("supply exactly one of fixed matching T or grey tau")
        if self.temperature_k is not None:
            object.__setattr__(self,"temperature_k",positive(self.temperature_k,"temperature"))
        if self.tau is not None:
            object.__setattr__(self,"tau",nonnegative(self.tau,"tau"))


@dataclass(frozen=True)
class MassState:
    radius_cm: float
    mass_g: float
    pressure_cgs: float
    temperature_k: float
    density_cgs: float
    composition: Abundances | Composition
    eos: str = "ideal_gas"

    @property
    def specific_internal_energy(self):
        return specific_internal_energy(self.pressure_cgs,self.temperature_k,self.density_cgs,self.eos)

    @property
    def nabla_ad(self):
        return adiabatic_gradient(self.pressure_cgs,self.temperature_k,self.eos)


def isotope_electron_scattering(state):
    """Thomson scattering using isotope electron abundance, not H+Z proxy."""
    if not isinstance(state.composition,Abundances):
        raise TypeError("isotope opacity requires Abundances")
    return SIGMA_T_CGS/M_U_CGS*state.composition.electron_fraction


@dataclass(frozen=True)
class MassProfile:
    mass_g: np.ndarray
    radius_cm: np.ndarray
    pressure_cgs: np.ndarray
    temperature_k: np.ndarray
    density_cgs: np.ndarray
    luminosity_erg_s: np.ndarray
    net_heating_erg_g_s: np.ndarray
    opacity_cgs: np.ndarray
    nabla_rad: np.ndarray
    nabla: np.ndarray
    convective: np.ndarray
    effective_temperature_k: float
    surface_pressure_cgs: float
    tau: float | None
    max_rms_residual: float
    boundary_residual: float
    solver_nodes: int
    eos: str = "ideal_gas"

    def __post_init__(self):
        validate_eos(self.eos)
        if self.eos=="research_fermi_gas" and (np.any(np.asarray(self.temperature_k)<5e6) or
                np.any(np.asarray(self.temperature_k)>4e7) or np.any(np.asarray(self.density_cgs)<1.) or
                np.any(np.asarray(self.density_cgs)>200.)):
            raise ValueError("research Fermi profile outside hot EOS domain")
        names=("mass_g","radius_cm","pressure_cgs","temperature_k","density_cgs",
               "luminosity_erg_s","net_heating_erg_g_s","opacity_cgs","nabla_rad","nabla","convective")
        size=len(self.mass_g)
        for n in names:
            raw=np.asarray(getattr(self,n))
            if raw.shape!=(size,) or size<3 or (n=="convective" and raw.dtype!=np.bool_):
                raise ValueError("invalid profile array")
            a=np.array(raw,dtype=bool if n=="convective" else float,copy=True)
            if not np.all(np.isfinite(a)):
                raise ValueError("nonfinite profile")
            a.setflags(write=False)
            object.__setattr__(self,n,a)
        if (self.mass_g[0]!=0 or self.radius_cm[0]!=0 or self.luminosity_erg_s[0]!=0
            or np.any(np.diff(self.mass_g)<=0) or np.any(np.diff(self.radius_cm)<=0)
            or np.any(self.luminosity_erg_s<0)
            or any(np.any(getattr(self,n)<=0) for n in ("pressure_cgs","temperature_k","density_cgs","opacity_cgs"))
            or not np.array_equal(self.convective,self.nabla_rad>self.nabla_ad)
            or not np.allclose(self.nabla,np.minimum(self.nabla_rad,self.nabla_ad),rtol=1e-12,atol=1e-15)):
            raise ValueError("invalid physical mass profile")
        for n in ("effective_temperature_k","max_rms_residual","boundary_residual"):
            nonnegative(getattr(self,n),n)
        positive(self.surface_pressure_cgs,"surface pressure")
        if self.tau is not None:
            nonnegative(self.tau,"tau")
        if not isinstance(self.solver_nodes,int) or self.solver_nodes<8:
            raise ValueError("invalid solver node count")
    @property
    def nabla_ad(self):
        ar=np.asarray(adiabatic_gradient(self.pressure_cgs,self.temperature_k,self.eos))
        ar.setflags(write=False)
        return ar

    @property
    def specific_internal_energy_erg_g(self):
        ar=np.asarray(specific_internal_energy(self.pressure_cgs,self.temperature_k,self.density_cgs,self.eos))
        ar.setflags(write=False)
        return ar

    @property
    def radius_surface_cm(self):
        return float(self.radius_cm[-1])

    @property
    def mass_total_g(self):
        return float(self.mass_g[-1])

    @property
    def surface_luminosity(self):
        return float(self.luminosity_erg_s[-1])


def _constant_or_callable(comp):
    if isinstance(comp,(Composition,Abundances)):
        return lambda _: comp
    if callable(comp):
        return comp
    raise TypeError("composition must be a composition or mass-coordinate callable")


def _require_nonnegative_luminosity(h):
    """Check the scalar dense h=L/(M*eps0*x^3) spline on its full domain.

    For x>0 the signs of h and L coincide. A piecewise cubic can attain
    its minimum at either endpoint or at a real stationary point inside
    a segment. Check both one-sided endpoints independently; the reported
    output grid plays no role. This qualifies the numerical interpolant,
    not an unresolved physical feature below the innermost BVP node.
    """
    c=h.c
    width=np.diff(h.x)
    if not (np.all(np.isfinite(c)) and np.all(np.isfinite(width))
            and np.all(width>0)):
        raise StructureError("invalid dense luminosity spline")
    right=np.zeros_like(width)
    for coefficient in c:
        right=right*width+coefficient
    stationary=h.derivative().roots(extrapolate=False,discontinuity=False)
    # PPoly uses nan to mark an interval of identically zero derivative.
    # Such constant pieces are already covered by their endpoints.
    stationary=stationary[~np.isnan(stationary)]
    if not np.all(np.isfinite(stationary)):
        raise StructureError("invalid dense luminosity extrema")
    extrema=h(stationary,extrapolate=False)
    values=np.concatenate((c[-1],right,extrema))
    if not np.all(np.isfinite(values)):
        raise StructureError("invalid dense luminosity extrema")
    if np.any(values<0):
        raise StructureError("unsupported negative luminosity in dense fixed mass solution")


def solve_mass_structure(boundary: MassBoundary, scales: Scales, composition,
                         opacity: Callable[[MassState],float],
                         heating: Callable[[MassState],float], *, mesh_points=64,
                         points=501, tolerance=1e-7, center_fraction=1e-3,
                         max_nodes=10000, initial: MassProfile | None=None, eos="ideal_gas"):
    """Fixed mass regular-center BVP; radius and luminosity are outcomes.

    Use x=(m/M)^(1/3), z=r/(R0*x), h=L/(M*eps0*x^3), log P/P0,
    log T/T0. R0 is a normalization, not the matching radius. Heating
    may be signed (gravothermal term), but negative enclosed luminosity
    in an accepted solution is outside the present transport scope.
    Composition is evaluated in physical mass coordinate (grams).
    """
    if not isinstance(boundary,MassBoundary) or not isinstance(scales,Scales):
        raise TypeError("invalid boundary or scales")
    for n,lo in ((mesh_points,8),(points,3),(max_nodes,mesh_points)):
        if not isinstance(n,int) or isinstance(n,bool) or n<lo:
            raise ValueError("invalid mesh size")
    x0=positive(center_fraction,"center fraction")
    tol=positive(tolerance,"tolerance")
    if not 1e-7<=x0<=.01 or not 1e-10<=tol<=.01:
        raise ValueError("center fraction or tolerance outside supported range")
    validate_eos(eos)
    comp_at=_constant_or_callable(composition)
    M=boundary.mass_g
    d0,T0,e0=scales.density_cgs,scales.temperature_k,scales.heating_cgs
    R0=(3*M/(4*math.pi*d0))**(1/3)
    L0=M*e0
    mu0=positive(comp_at(0).mu,"mean molecular weight")
    P0=K_B_CGS*T0*d0/(M_U_CGS*mu0)
    if eos=="gas_radiation":
        P0+=A_RAD_CGS*T0**4/3
    elif eos=="research_fermi_gas":
        P0=evaluate_hot_fermi(d0,T0,comp_at(0),radiation=False).pressure_cgs
    grav=3*G_CGS*M*M/(4*math.pi*R0**4*P0)
    rad=3*P0*e0/(16*math.pi*A_RAD_CGS*C_CGS*G_CGS*T0**4)
    bp=math.log(boundary.pressure_cgs/P0)
    grey=boundary.tau is not None
    gf=(.75*(boundary.tau+2/3)*L0/(4*math.pi*R0**2*SIGMA_SB_CGS*T0**4)
        if grey else None)
    bt=.25*math.log(gf) if grey else math.log(boundary.temperature_k/T0)

    def local(x,z,p,t):
        m=float(M*x**3)
        c=comp_at(m)
        P,T=float(P0*p),float(T0*t)
        rho=gas_radiation_density(P,T,c,eos)
        return MassState(float(R0*x*z),m,P,T,rho,c,eos)

    def fields(x,y):
        z,h,p,t=np.exp(y[0]),y[1],np.exp(y[2]),np.exp(y[3])
        states=[local(xi,zi,pi,ti) for xi,zi,pi,ti in zip(x,z,p,t)]
        rho=np.array([s.density_cgs/d0 for s in states])
        eps=np.array([float(heating(s))/e0 for s in states])
        if not np.all(np.isfinite(eps)):
            raise ValueError("nonfinite heating")
        kap=np.array([positive(opacity(s),"opacity") for s in states])
        grad=rad*kap*p*h/t**4
        dlp=-grav*x/(z**4*p)
        nad=adiabatic_gradient(P0*p,T0*t,eos)
        deriv=np.vstack(((1/(rho*z**3)-1)/x,3*(eps-h)/x,dlp,np.minimum(grad,nad)*dlp))
        return deriv,states,eps,kap,grad

    def fun(x,y):
        return fields(x,y)[0]

    def bc(ya,yb):
        za,pa,ta=math.exp(ya[0]),math.exp(ya[2]),math.exp(ya[3])
        s=local(x0,za,pa,ta)
        # r/m^(1/3) and L/m central limits (O(x0²)).
        surface=(math.exp(4*yb[3]+2*yb[0])-gf*yb[1] if grey else yb[3]-bt)
        return np.array([math.log((s.density_cgs/d0)*za**3),ya[1]-float(heating(s))/e0,
                         yb[2]-bp,surface])

    mesh=np.unique(np.r_[np.geomspace(x0,.05,mesh_points//2),
                         np.linspace(.05,1,mesh_points-mesh_points//2+1)])
    if initial is None:
        # Approximate a smooth finite-pressure configuration using only scales.
        p_guess=bp*mesh**2
        t_guess=bt*mesh**2
        z_guess=np.exp((t_guess-p_guess)/3)
        h_guess=[float(heating(local(x,z,math.exp(p),math.exp(t))))/e0
                 for x,z,p,t in zip(mesh,z_guess,p_guess,t_guess)]
        guess=np.vstack((np.log(z_guess),h_guess,p_guess,t_guess))
    else:
        if abs(initial.mass_total_g/M-1)>1e-12:
            raise ValueError("initial mass must match")
        mm=M*mesh**3
        # r is cubic-root in mass near the center; interpolate its regular ratio.
        xi=(initial.mass_g[1:]/M)**(1/3)
        zz=np.interp(mesh,xi,initial.radius_cm[1:]/(R0*xi))
        hh=np.interp(mm,initial.mass_g[1:],initial.luminosity_erg_s[1:]/(e0*initial.mass_g[1:]))
        pp=np.interp(mm,initial.mass_g,initial.pressure_cgs)/P0
        tt=np.interp(mm,initial.mass_g,initial.temperature_k)/T0
        guess=np.vstack((np.log(zz),hh,np.log(pp),np.log(tt)))
    try:
        with np.errstate(over="raise",invalid="raise",divide="raise"):
            sol=solve_bvp(fun,bc,mesh,guess,tol=tol,max_nodes=max_nodes,bc_tol=tol)
        if not sol.success:
            raise StructureError(f"fixed mass BVP failed: {sol.message}")
        rms=float(np.max(sol.rms_residuals))
        bcr=float(np.max(abs(bc(sol.y[:,0],sol.y[:,-1]))))
        if not (math.isfinite(rms) and math.isfinite(bcr) and rms<=tol and bcr<=tol):
            raise StructureError("fixed mass residual gate failed")
        # SciPy returns all four BVP fields in one PPoly (coefficient,
        # interval, field). The regularized luminosity h is field 1.
        _require_nonnegative_luminosity(PPoly(sol.sol.c[:,:,1],sol.sol.x,extrapolate=False))
        x=np.r_[0.,np.linspace(x0,1,points-1)]
        y=sol.sol(x[1:])
        slope=fun(x[1:2],y[:,:1])[:,0]
        # Smooth central extrapolation with x² correction for P and T.
        yc=y[:,0].copy()
        yc[2:]-=.5*x0*slope[2:]
        # Re-evaluate exact regular center L/m and r/m^(1/3).
        s0=local(0.,math.exp(yc[0]),math.exp(yc[2]),math.exp(yc[3]))
        yc[0]=-math.log(s0.density_cgs/d0)/3
        yc[1]=heating(s0)/e0
        yy=np.column_stack((yc,y))
        z=np.exp(yy[0]); h=yy[1]; p=np.exp(yy[2]); t=np.exp(yy[3])
        m=M*x**3; r=R0*x*z; L=L0*x**3*h
        states=[local(xi,zi,pi,ti) for xi,zi,pi,ti in zip(x,z,p,t)]
        rho=np.array([s.density_cgs for s in states])
        kap=np.array([positive(opacity(s),"opacity") for s in states])
        eps=np.array([float(heating(s)) for s in states])
        nrad=rad*kap*p*h/t**4
        if (np.any(L<0) or np.any(np.diff(r)<=0) or
            not all(np.all(np.isfinite(a)) for a in (m,r,L,rho,kap,eps,nrad,p,t))):
            raise StructureError("unsupported negative luminosity or invalid profile")
        teff=(L[-1]/(4*math.pi*r[-1]**2*SIGMA_SB_CGS))**.25
        if grey and (teff<=0 or abs(t[-1]*T0/grey_temperature(teff,boundary.tau)-1)>tol):
            raise StructureError("grey boundary consistency failed")
        nad=adiabatic_gradient(P0*p,T0*t,eos)
        return MassProfile(m,r,P0*p,T0*t,rho,L,eps,kap,nrad,np.minimum(nrad,nad),nrad>nad,
                           float(teff),boundary.pressure_cgs,boundary.tau,rms,bcr,len(sol.x),eos)
    except (ValueError,OverflowError,FloatingPointError,ZeroDivisionError) as exc:
        raise StructureError(f"invalid fixed mass solve: {exc}") from exc
