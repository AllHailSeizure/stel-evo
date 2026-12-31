"""Hot fully-ionized isotope-resolved nonrelativistic Fermi gas reference.

A bounded research EOS, not validated stellar microphysics. No atomic binding,
ionization, Coulomb, relativistic or pair terms. Thermal energy excludes rest
and nuclear binding; radiation is explicitly selected. Baryonic mass basis
and active + spectator charge/molar inventories are kept exact.
"""
from dataclasses import dataclass
import math

import numpy as np
from scipy.optimize import brentq
from scipy.special import expit, roots_legendre

from .hydrogen import A,Abundances
from .ionization_reference import H_CGS,M_E_CGS
from .microphysics import A_RAD_CGS,K_B_CGS,M_U_CGS

# Fixed quadrature and bracket valid over the declared hot density/T domain.
# Direct independent adaptive quadrature is used in the verification tests.
_ETA_MIN=-50.
_ETA_MAX=3.
_z,_w=roots_legendre(80)
_z=(_z+1)*math.sqrt(_ETA_MAX+80)/2
_w=_w*math.sqrt(_ETA_MAX+80)/2
_weight=np.array([2*_w*_z**p/math.gamma(j+1) for j,p in ((-.5,0),(.5,2),(1.5,4))])
for _array in (_z,_w,_weight):
    _array.setflags(write=False)


def fermi_moments(eta):
    """Normalized F_{-1/2}, F_{1/2}, F_{3/2} on an explicit eta bracket."""
    eta=float(eta)
    if not math.isfinite(eta) or not _ETA_MIN<=eta<=_ETA_MAX:
        raise ValueError("hot Fermi integral eta outside validated numerical bracket")
    return tuple(_weight @ expit(eta-_z*_z))


def _inventory(composition):
    if not isinstance(composition,Abundances):
        raise TypeError("explicit isotope-resolved Abundances required")
    yi=math.fsum((*composition.Y,*(s.Y for s in composition.spectators)))
    ye=composition.electron_fraction
    if not (yi>0 and ye>0 and ye<=1+1e-10):
        raise ValueError("invalid fully ionized isotope inventory")
    return yi,ye


def _temperature(t):
    t=float(t)
    if not math.isfinite(t) or not 5e6<=t<=4e7:
        raise ValueError("hot Fermi EOS temperature domain 5e6..4e7 K")
    return t


def _density(rho):
    rho=float(rho)
    if not math.isfinite(rho) or not 1.<=rho<=200.:
        raise ValueError("hot Fermi EOS density domain 1..200 g/cm^3")
    return rho


def _scale(t):
    return 2*(math.sqrt(2*math.pi*M_E_CGS*K_B_CGS*t)/H_CGS)**3


def _solve_eta(residual):
    if residual(_ETA_MIN)>=0 or residual(_ETA_MAX)<=0:
        raise ValueError("hot Fermi EOS state outside numerical eta bracket")
    return brentq(residual,_ETA_MIN,_ETA_MAX,xtol=1e-13,rtol=1e-14)


def invert_hot_fermi_pressure(pressure_cgs,temperature_k,composition,*,radiation):
    """Invert P in a single monotonic eta root, not nested density roots."""
    t=_temperature(temperature_k)
    p=float(pressure_cgs)
    if type(radiation) is not bool or not math.isfinite(p) or p<=0:
        raise ValueError("finite positive pressure and explicit radiation bool required")
    yi,ye=_inventory(composition)
    pr=A_RAD_CGS*t**4/3 if radiation else 0.
    kt=K_B_CGS*t
    s=_scale(t)
    target=(p-pr)/(s*kt)
    if target<=0:
        raise ValueError("pressure below photon contribution")
    def residual(eta):
        _,fh,fp=fermi_moments(eta)
        return (yi/ye*fh+fp)/target-1.
    eta=_solve_eta(residual)
    rho=s*fermi_moments(eta)[1]*M_U_CGS/ye
    # Numerical round-off at the declared closed boundary is tolerated by
    # a relative 2e-12 only; values genuinely outside are not extrapolated.
    if rho<1 and 1-rho<=2e-12:
        rho=1.
    elif rho>200 and rho/200-1<=2e-12:
        rho=200.
    return _density(rho)


@dataclass(frozen=True)
class FullyIonizedFermiState:
    density_cgs: float
    temperature_k: float
    radiation: bool
    ion_fraction: float
    electron_fraction: float
    electron_eta: float
    pressure_cgs: float
    gas_pressure_cgs: float
    ion_pressure_cgs: float
    electron_pressure_cgs: float
    internal_energy_erg_g: float
    helmholtz_erg_g: float
    entropy_erg_g_k: float
    cv_erg_g_k: float
    chi_rho: float
    chi_t: float
    gamma1: float
    gamma3_minus_one: float
    nabla_ad: float
    charge_neutrality_relative_residual: float
    ion_classical_fugacity_max: float


def evaluate_hot_fermi(density_cgs,temperature_k,composition,*,radiation):
    """Explicit fully-ionized EOS at exact active/spectator isotope composition.

    No ionization equilibrium implied, no binding offsets in thermal energy;
    the ion translational partition function uses unit spin degeneracy and
    mass A*m_u. Its composition-dependent entropy zero is specified, not a
    match to atomic partition tables. The domain is numerical only.
    """
    rho,t=_density(density_cgs),_temperature(temperature_k)
    if type(radiation) is not bool:
        raise ValueError("explicit radiation bool required")
    yi,ye=_inventory(composition)
    kt=K_B_CGS*t
    s=_scale(t)
    nb=rho/M_U_CGS
    ne=nb*ye
    eta=_solve_eta(lambda v:s*fermi_moments(v)[1]/ne-1.)
    fm,fh,fp=fermi_moments(eta)
    neutrality=abs(s*fh/ne-1.)
    if neutrality>1e-10:
        raise ValueError("hot Fermi electron neutrality unresolved")
    pi=nb*kt*yi
    pe=s*kt*fp
    pr=A_RAD_CGS*t**4/3 if radiation else 0.
    p=pi+pe+pr
    # eta_rho=Fhalf/Fminus, eta_T=-1.5 eta_rho; differentiate
    # nonrelativistic ideal electron pressure from the same Fermi moments.
    pe_rho=kt*ne*fh/fm
    pe_t=2.5*pe-1.5*pe_rho
    chi_rho=(pi+pe_rho)/p
    chi_t=(pi+pe_t+4*pr)/p
    u=(1.5*(pi+pe)+3*pr)/rho
    cv=(1.5*(pi+pe_t)+12*pr)/(rho*t)
    g3=p*chi_t/(rho*t*cv)
    g1=chi_rho+chi_t*g3
    fion=0.
    maxfugacity=0.
    for aa,yy in (*zip(A,composition.Y),*((sp.A,sp.Y) for sp in composition.spectators)):
        if yy==0:
            continue
        number=nb*yy
        lam=H_CGS/math.sqrt(2*math.pi*aa*M_U_CGS*kt)
        z=number*lam**3
        maxfugacity=max(maxfugacity,z)
        fion+=number*kt*(math.log(z)-1.)
    if maxfugacity>.01:
        raise ValueError("hot Fermi classical ion fugacity exceeds .01")
    f=(fion+ne*kt*eta-pe-pr)/rho
    entropy=(u-f)/t
    if not all(math.isfinite(x) for x in (p,u,cv,f,entropy,g3,g1,chi_t,chi_rho)) or min(cv,g1,g3,chi_rho)<=0:
        raise ValueError("hot Fermi nonfinite or unstable state")
    return FullyIonizedFermiState(rho,t,radiation,yi,ye,eta,p,pi+pe,pi,pe,u,f,entropy,
                                  cv,chi_rho,chi_t,g1,g3,g3/g1,neutrality,maxfugacity)
