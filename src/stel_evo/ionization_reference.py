"""Fixed-composition ideal H/He ionization and Fermi-electron research EOS.

A numerical reference, not a validated stellar EOS or evolution route.
No metals, molecules, excited states, Coulomb or pressure ionization, or
relativistic electrons/pairs. Energy zero: isolated neutral ground states.
"""
from dataclasses import dataclass
import math

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import expit, logsumexp

from .microphysics import K_B_CGS,M_U_CGS,A_RAD_CGS
H_CGS=6.62607015e-27
M_E_CGS=9.1093837139e-28
EV_ERG=1.602176634e-12
# NIST ASD (2024) isolated atom ground-state ionization energies, eV.
H_ION_EV=13.598434599702
HE1_ION_EV=24.587389011
HE2_ION_EV=54.4177655282


def _fermi_integrals(eta):
    """Normalized F_j(eta), j=-1/2,1/2,3/2; x=p²/(2mkT)."""
    # x=z² removes the inverse-square-root endpoint singularity.
    # Rescale the Boltzmann tail to keep relative accuracy at tiny fugacity.
    shift=min(eta,0.)
    prefactor=math.exp(shift)
    upper=math.sqrt(max(eta,0.)+80.)
    vals=[]
    for j,power in ((-.5,0),(.5,2),(1.5,4)):
        denom=math.gamma(j+1)
        def f(z):
            # log(expit(eta-z²))=-logaddexp(0,z²-eta)
            return z**power*math.exp(-float(np.logaddexp(0.,z*z-eta))-shift)
        integral=quad(f,0.,upper,epsabs=0.,epsrel=2e-12,limit=200)[0]
        vals.append(2*prefactor/denom*integral)
    return tuple(vals)


@dataclass(frozen=True)
class HHeIonizationState:
    density_cgs: float
    temperature_k: float
    h_mass_fraction: float
    he_mass_fraction: float
    radiation: bool
    ionization_mode: str
    h_fractions: tuple[float,...]
    he_fractions: tuple[float,...]
    electron_fraction: float
    electron_eta: float
    pressure_cgs: float
    gas_pressure_cgs: float
    electron_pressure_cgs: float
    ionization_energy_erg_g: float
    internal_energy_erg_g: float
    helmholtz_erg_g: float
    entropy_erg_g_k: float
    cv_erg_g_k: float
    chi_rho: float
    chi_t: float
    gamma1: float
    gamma3_minus_one: float
    nabla_ad: float
    ion_classical_fugacity_max: float
    charge_neutrality_relative_residual: float


def _stages(eta,t,levels,weights,ionization_mode):
    q=np.arange(len(levels),dtype=float)
    e=np.asarray(levels,dtype=float)*EV_ERG
    g=np.asarray(weights,dtype=float)
    logweights=np.log(g)-e/(K_B_CGS*t)-q*eta
    if ionization_mode=="fully_ionized":
        prob=np.zeros_like(q)
        prob[-1]=1.
    else:
        prob=np.exp(logweights-logsumexp(logweights))
    meanq=float(q@prob)
    meane=float(e@prob)
    dq=q-meanq
    de=e-meane
    return (prob,q,e,g,meanq,meane,float(prob@(dq*dq)),
            float(prob@(dq*de)),float(prob@(de*de)))


def evaluate_ideal_hhe(density_cgs,temperature_k,h_mass_fraction,he_mass_fraction,*,
                       radiation,ionization_mode):
    """Explicit numerical prototype, fixed H1/He4 baryonic composition.

    Classical ground-state ions/atoms, ideal nonrelativistic Fermi electrons.
    Radiation and either equilibrium ionization or the fixed fully ionized
    control must be explicitly selected; no silent source/model switching.
    The numerical box is not a physical validity claim. Reject classical-ion
    fugacity above .01 or unsupported species rather than extrapolating.
    """
    rho,t,x,y=map(float,(density_cgs,temperature_k,h_mass_fraction,he_mass_fraction))
    if (not all(math.isfinite(v) for v in (rho,t,x,y)) or not 1e-10<=rho<=200.
            or not 5e3<=t<=4e7 or x<0 or y<0 or abs(x+y-1.)>1e-12):
        raise ValueError("ideal H/He research domain: 1e-10<=rho<=200, 5e3<=T<=4e7, X+Y=1")
    if type(radiation) is not bool:
        raise ValueError("explicit radiation bool required")
    if ionization_mode not in ("equilibrium","fully_ionized"):
        raise ValueError("choose explicit ionization_mode equilibrium or fully_ionized")
    kt=K_B_CGS*t
    lam=H_CGS/math.sqrt(2*math.pi*M_E_CGS*kt)
    nscale=2/lam**3
    nb=rho/M_U_CGS
    elements=((x,1.,(0.,H_ION_EV),(2.,1.)),
              (y/4,4.,(0.,HE1_ION_EV,HE1_ION_EV+HE2_ION_EV),(1.,2.,1.)))

    def stage_data(eta):
        return tuple(_stages(eta,t,e,g,ionization_mode) for _,_,e,g in elements)

    def residual(eta):
        _,fhalf,_=_fermi_integrals(eta)
        stages=stage_data(eta)
        charge=sum(m*st[4] for (m,*_),st in zip(elements,stages))
        # Monotonic neutrality; work on the common baryonic abundance scale.
        return nscale/nb*fhalf-charge

    # The upper estimate uses the fully-ionized electron ceiling and the
    # degenerate F_1/2 asymptote. This keeps the neutrality bracket meaningful
    # even for deliberately nonphysical fixed-ionization cold controls.
    maximum_fhalf=nb*(x+y/2)/nscale
    upper=max(120.,(3*math.sqrt(math.pi)*maximum_fhalf/4)**(2/3)+40.)
    if not residual(-120.)<0<residual(upper):
        raise ValueError("ideal H/He electron-neutrality root not bracketed")
    eta=brentq(residual,-120.,upper,xtol=2e-13,rtol=1e-14)
    fm,fh,fp=_fermi_integrals(eta)
    stages=stage_data(eta)
    free=nscale*fh/nb
    charge=sum(v[0]*s[4] for v,s in zip(elements,stages))
    neutrality=abs(free-charge)/max(free,charge,1e-300)
    if neutrality>1e-10:
        raise ValueError("ideal H/He charge-neutrality solve unresolved")
    qvar=sum(v[0]*s[6] for v,s in zip(elements,stages))
    qecov=sum(v[0]*s[7] for v,s in zip(elements,stages))
    evar=sum(v[0]*s[8] for v,s in zip(elements,stages))
    ne=nscale*fh
    pe=nscale*kt*fp
    ne_eta=nscale*fm
    denom=ne_eta+nb*qvar
    eta_rho=ne/denom
    eta_t=(nb*qecov/kt-1.5*ne)/denom
    pi=nb*kt*(x+y/4)
    pr=A_RAD_CGS*t**4/3 if radiation else 0.
    p=pi+pe+pr
    dp_e_rho=kt*ne*eta_rho
    dp_e_t=2.5*pe+kt*ne*eta_t
    p_rho=pi+dp_e_rho
    p_t=pi+dp_e_t+4*pr
    ui=sum(v[0]*s[5] for v,s in zip(elements,stages))/M_U_CGS
    du_i_t=(evar/kt-qecov*eta_t)/M_U_CGS
    u=(1.5*(pi+pe)+3*pr)/rho+ui
    cv=(1.5*(pi+dp_e_t)+12*pr)/rho/t+du_i_t/t
    chi_rho=p_rho/p
    chi_t=p_t/p
    gm3=p*chi_t/(rho*t*cv)
    gm1=chi_rho+chi_t*gm3

    # Helmholtz energy uses a common baryonic ion mass A*m_u for every
    # ionization stage, consistently with the Saha ratio assumptions.
    f_ions=0.
    maxfugacity=0.
    for (v,aa,_,_),st in zip(elements,stages):
        if v==0:
            continue
        probs,_,e,g,*_=st
        lam_i=H_CGS/math.sqrt(2*math.pi*aa*M_U_CGS*kt)
        for prob,en,deg in zip(probs,e,g):
            if prob==0:
                continue
            number=nb*v*prob
            fugacity=number*lam_i**3/deg
            maxfugacity=max(maxfugacity,fugacity)
            f_ions+=number*(kt*(math.log(fugacity)-1)+en)
    if maxfugacity>.01:
        raise ValueError("classical ion/atom fugacity exceeds .01 in ideal H/He research model")
    f=(f_ions+ne*kt*eta-pe-pr)/rho
    entropy=(u-f)/t
    if not all(math.isfinite(v) for v in (p,u,f,entropy,cv,chi_rho,chi_t,gm3,gm1)) or cv<=0 or chi_rho<=0:
        raise ValueError("nonfinite/unstable ideal H/He reference state")
    return HHeIonizationState(rho,t,x,y,radiation,ionization_mode,tuple(stages[0][0]),tuple(stages[1][0]),
                              charge,eta,p,pi+pe,pe,ui,u,f,entropy,cv,chi_rho,chi_t,
                              gm1,gm3,gm3/gm1,maxfugacity,neutrality)
