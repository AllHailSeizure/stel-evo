"""Explicit hot, fully ionized LTE opacity reference in cgs.

Only Thomson scattering and classical free-free absorption with a specified
constant Gaunt factor are included. This is NOT an OPAL/OPLIB table or a
prescription for cooler, partially ionized stellar envelopes.
"""
from dataclasses import dataclass
import math

import numpy as np
from scipy.special import roots_laguerre

from .hydrogen import Abundances, Z
from .microphysics import K_B_CGS, M_U_CGS, SIGMA_T_CGS, positive, nonnegative

H_CGS=6.62607015e-27
FREE_FREE_CGS=3.7e8  # rounded classical coefficient for T in K, nu in Hz

# Quadrature applies only to positive monochromatic free-free and scattering
# with a constant Gaunt factor. Integrate against exp(-x), x=h nu/(kT).
_nodes,_weights=roots_laguerre(128)
_one_minus=-np.expm1(-_nodes)
_shape=_one_minus/_nodes**3
_weight=_weights*_nodes**4/_one_minus**2
_NORMALIZATION=4*math.pi**4/15
for _array in (_nodes,_weights,_one_minus,_shape,_weight):
    _array.setflags(write=False)


def combined_rosseland(scattering_cgs, free_free_scale_cgs):
    """Mean of TOTAL monochromatic opacity, not sum of separately averaged terms.

    kappa(x)=scattering + free_free_scale * (1-exp(-x))/x^3.
    Both input coefficients in cm^2/g. Zero individual terms are allowed as
    numerical controls, but transparent material has no diffusion opacity.
    """
    s=nonnegative(scattering_cgs,"scattering opacity")
    f=nonnegative(free_free_scale_cgs,"free-free scale")
    scale=max(s,f)
    if scale==0:
        raise ValueError("nonzero opacity required")
    if f==0:
        return s
    # Normalize before inversion so that very large/small opacities do not
    # overflow intermediate quadrature reciprocals.
    inv=np.sum(_weight/(s/scale+(f/scale)*_shape))
    return positive(scale*(_NORMALIZATION/inv),"Rosseland opacity")


@dataclass(frozen=True)
class FullyIonizedFreeFreeRosseland:
    """Candidate diffusion opacity with fixed positive, explicit Gaunt factor.

    Uses actual isotope electron and squared ion-charge moments. Scope is
    deliberately the prior M3 numerical hot domain, not a validated physical
    coverage claim; bound opacity, electron degeneracy, relativistic scattering,
    conduction and real frequency-dependent Gaunt factors are absent.
    """
    gaunt_factor: float

    def __post_init__(self):
        object.__setattr__(self,"gaunt_factor",positive(self.gaunt_factor,"Gaunt factor"))

    def __call__(self,state):
        c=state.composition
        if not isinstance(c,Abundances):
            raise TypeError("isotope-resolved composition required for free-free opacity")
        rho,t=positive(state.density_cgs,"density"),positive(state.temperature_k,"temperature")
        if not (1<=rho<=200 and 5e6<=t<=4e7):
            raise ValueError("candidate free-free opacity outside hot numerical domain")
        ye=c.electron_fraction
        ion_charge2=float((Z*Z) @ c.Y)
        # n_e=rho*Ye/m_u, sum(Z_i^2 n_i)=rho*sum(Z_i^2 Y_i)/m_u.
        s=SIGMA_T_CGS*ye/M_U_CGS
        f=(FREE_FREE_CGS*(H_CGS/K_B_CGS)**3*self.gaunt_factor
           *rho*ye*ion_charge2/(M_U_CGS**2*t**3.5))
        return combined_rosseland(s,f)
