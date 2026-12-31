"""Opt-in numerical screening diagnostics, not a nuclear network route.

Two distinct literature formulations; neither validates a full stellar model.
The 2007 OCP fit adapted by MESA uses its exact mixture moments/constants and
is not an electron-response model. The 2009/2012 composed estimate treats
fully ionized classical ions and ideal nonrelativistic Fermi electrons.
Only positive ion-ion pairs are evaluated; pep/electron capture is excluded.
"""
from dataclasses import dataclass
import math

from .fully_ionized_reference import evaluate_hot_fermi, fermi_moments
from .hydrogen import Abundances
from .microphysics import M_U_CGS

# Exact pinned MESA constants (used by the standalone source comparator).
_MU=1/6.02214076e23
_E=(2.99792458e10/10)*1.602176634e-19
_K=1.380649e-16
_HBAR=6.62607015e-27/(2*math.pi)


def _positive(values):
    if any(isinstance(v,bool) or not math.isfinite(v) or v<=0 for v in values):
        raise ValueError("finite positive state and pair required")


def mesa_2007_factor(rho,t,abar,zbar,z1,z2):
    """Re-express MESA r26.4.1's unclamped positive-pair 2007 fit.

    No blend/floor/cap extrapolation. The historical zbar<=1 identity is
    exposed exactly for source parity, not endorsed as physical screening.
    This routine only compares the frozen source, not a complete MESA run.
    """
    _positive((rho,t,abar,zbar,z1,z2))
    if zbar<=1:
        return 1.
    n=rho/(_MU*abar)
    ae=(3/(4*math.pi*n*zbar))**(1/3)
    aij=ae*(z1**(1/3)+z2**(1/3))/2
    tp=_HBAR*math.sqrt(4*math.pi*z1*z2*_E**2*n/(_MU*abar))/_K
    g=z1*z2*_E**2/(aij*_K*t)
    if not t/tp>.2 or not g<590:
        raise ValueError("source-fit clamp/blend excluded")
    z=(4/3*(tp/(math.pi*t))**2)**(1/3)
    u=1+.022*z+(.41-.6/g)*z*z+(.06+2.2/g)*z**3
    if not u>0:
        raise ValueError("invalid effective coupling")
    ge=g/u**(1/3)
    h=ge**1.5*(2.7822/math.sqrt(98.34+ge)+(math.sqrt(3)-2.7822/math.sqrt(98.34))/(1+ge))
    h+=-1.7476*ge**2/(66.07+ge)+1.12*ge**2/(65+ge**2)
    if not 0<=h<295:
        raise ValueError("source-fit exponent clamp excluded")
    return math.exp(h)


def _small_difference(x,shape):
    # Stable analytic Taylor sums for x<1e-3; avoid subtracting equal terms.
    if shape=="sqrt_asinh":
        # sqrt(x(1+x))-asinh(sqrt(x)), derivative sqrt(x)/sqrt(1+x).
        return x**1.5*(2/3-x/5+3*x*x/28-5*x**3/72+35*x**4/704)
    if shape=="sqrt_atan":
        return x**1.5*(1/3-x/5+x*x/7-x**3/9+x**4/11)
    if shape=="log":
        return x*x*(.5-x/3+x*x/4-x**3/5+x**4/6)
    raise ValueError("unknown stable difference")


def ocp_free_energy(g):
    """Dimensionless classical rigid-background OCP f0, CD09 equation 24."""
    if not math.isfinite(g) or not 0<=g<=2000:
        raise ValueError("bounded free-energy evaluation")
    a1,a2=-.907,.62954
    a3=-math.sqrt(3)/2-a1/math.sqrt(a2)
    b1,b2,b3,b4=.00456,211.6,-.0001,.00462
    x=g/a2
    a=a2*_small_difference(x,"sqrt_asinh") if x<.001 else math.sqrt(g*(g+a2))-a2*math.asinh(math.sqrt(x))
    b=_small_difference(g,"sqrt_atan") if g<.001 else math.sqrt(g)-math.atan(math.sqrt(g))
    y=g/b2
    c=b2*_small_difference(y,"log") if y<.001 else g-b2*math.log1p(y)
    return a1*a+2*a3*b+b1*c+b3/2*math.log1p(g*g/b4)


@dataclass(frozen=True)
class PairScreeningDiagnostic:
    gamma_pair: float
    zeta: float
    weak_classical_h: float
    weak_fermi_h: float
    rigid_ion_h: float
    electron_response_h: float
    electron_eta: float
    response_ratio: float
    strong_fit_domain: bool


def mixed_pair_reference(rho,t,composition,*,z1,a1,z2,a2):
    """Compare the classical, Fermi weak and CD09+PC12 pair exponents.

    The latter is a deliberately composed *approximation*: CD09 Appendix
    weak-ion correction with PC12 Eq.21 electron response, and CD09 quantum
    factor as clarified in PC12 Eq.22. It is not PC12's full free energy,
    nor the MESA routine; hot EOS bounds and positive-pair constraints apply.
    Callers may inspect, never substitute for separately validated weak rates.
    """
    if not isinstance(composition,Abundances):
        raise TypeError("explicit isotope composition required")
    if any(type(v) is not int for v in (z1,a1,z2,a2)) or not (1<=z1<=a1 and 1<=z2<=a2):
        raise ValueError("positive ion-ion pair only; pep/capture unsupported")
    if max(z1,z2)/min(z1,z2)>10:
        raise ValueError("pair charge ratio outside CD09 fit scope")
    state=evaluate_hot_fermi(rho,t,composition,radiation=False)
    ne=rho/M_U_CGS*composition.electron_fraction
    ni2=rho/M_U_CGS*composition.ion_charge2
    fm,fh,_=fermi_moments(state.electron_eta)
    response=fm/fh
    kt=_K*t
    ae=(3/(4*math.pi*ne))**(1/3)
    ae_pair=ae*(z1**(1/3)+z2**(1/3))/2
    g_e=_E**2/(ae*kt)
    gi,gj,gc=(g_e*q**(5/3) for q in (z1,z2,z1+z2))
    g=z1*z2*_E**2/(ae_pair*kt)
    mu=M_U_CGS*a1*a2/(a1+a2)
    tau=(27*math.pi**2*mu*(z1*z2)**2*_E**4/(2*kt*_HBAR**2))**(1/3)
    zeta=3*g/tau
    if g>200 or zeta>8:
        raise ValueError("pair coupling outside bounded CD09 fit range")
    y=4*z1*z2/(z1+z2)**2
    q=(1+.013*y*y*zeta+.406*y**.14*zeta*zeta+(.062*y**.19+1.8/g)*zeta**3)**(1/3)
    c=3*z1*z2*math.sqrt(ni2/ne)/((z1+z2)**2.5-z1**2.5-z2**2.5)
    h_ion=(c+g*g)/(1+g*g)*(ocp_free_energy(gi/q)+ocp_free_energy(gj/q)-ocp_free_energy(gc/q))
    dion2=kt/(4*math.pi*_E**2*ni2)
    ktf2=4*math.pi*_E**2*ne*response/kt
    h_e=h_ion*math.sqrt(1+ktf2*(dion2+(.6*ae_pair)**2))
    common=z1*z2*_E**2/kt
    weak_classical=common*math.sqrt(1/dion2+4*math.pi*_E**2*ne/kt)
    weak_fermi=common*math.sqrt(1/dion2+ktf2)
    return PairScreeningDiagnostic(g,zeta,weak_classical,weak_fermi,h_ion,h_e,state.electron_eta,response,g>=1)
