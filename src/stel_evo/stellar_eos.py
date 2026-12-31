"""Fully ionized gas/blackbody-radiation thermodynamics, cgs.

The two analytic defaults omit electron degeneracy. The distinct
research_fermi_gas option enables a bounded nonrelativistic Fermi gas, without
photons. None includes partial ionization, Coulomb or molecular species. The photon contribution assumes LTE. These are
independently testable reference models, not a calibrated stellar EOS.
"""
import numpy as np

from .microphysics import A_RAD_CGS, K_B_CGS, M_U_CGS, positive
from .fully_ionized_reference import invert_hot_fermi_pressure


EOS_MODELS = ("ideal_gas", "gas_radiation", "research_fermi_gas")


def validate_eos(eos):
    if eos not in EOS_MODELS:
        raise ValueError("EOS must be ideal_gas, gas_radiation, or research_fermi_gas")


def _gas_fraction(pressure_cgs, temperature_k, eos):
    validate_eos(eos)
    pressure,temperature=np.broadcast_arrays(np.asarray(pressure_cgs,dtype=float),
                                             np.asarray(temperature_k,dtype=float))
    if (not np.all(np.isfinite(pressure)) or not np.all(pressure>0)
            or not np.all(np.isfinite(temperature)) or not np.all(temperature>0)):
        raise ValueError("finite positive EOS pressure and temperature required")
    if eos in ("ideal_gas","research_fermi_gas"):
        if eos=="research_fermi_gas" and (np.any(temperature<5e6) or np.any(temperature>4e7)):
            raise ValueError("hot Fermi EOS temperature domain 5e6..4e7 K")
        return np.ones_like(pressure)
    with np.errstate(over="raise",invalid="raise",divide="raise"):
        beta=1-(A_RAD_CGS/3)*temperature**4/pressure
    # Inverting P_total-P_rad at nearly zero gas pressure magnifies numerical
    # cancellation. Reject rather than inventing a floor or negative density.
    if np.any(beta<1e-8):
        raise ValueError("radiation pressure leaves unresolved or nonpositive gas pressure")
    return beta


def gas_radiation_density(pressure_cgs, temperature_k, composition, eos):
    """Invert total pressure to baryonic density for the selected composition."""
    p,t=positive(pressure_cgs,"pressure"),positive(temperature_k,"temperature")
    if eos=="research_fermi_gas":
        return invert_hot_fermi_pressure(p,t,composition,radiation=False)
    beta=float(_gas_fraction(p,t,eos))
    return positive(beta*p*M_U_CGS*positive(composition.mu,"mean molecular weight")/
                    (K_B_CGS*t),"density")


def adiabatic_gradient(pressure_cgs, temperature_k, eos):
    """(d ln T / d ln total P)_s at fixed composition and in LTE.

    The combined gas-photon reference follows from du+P d(1/rho)=0,
    u=(3 P_g/2 + 3 P_r)/rho; beta=P_g/P and
    nabla_ad=(8-6 beta)/(32-24 beta-3 beta^2). In the research gas-only
    Fermi mode, nonrelativistic ideal particle scale invariance gives exactly
    nabla_ad=2/5 and u=3P/(2rho), also with electron degeneracy. Radiation+
    Fermi requires composition-dependent derivatives and is not routed here.
    """
    beta=_gas_fraction(pressure_cgs,temperature_k,eos)
    return (8-6*beta)/(32-24*beta-3*beta**2)


def specific_internal_energy(pressure_cgs,temperature_k,density_cgs,eos):
    """Thermal gas+photon energy per gram, excluding rest/nuclear energy."""
    beta=_gas_fraction(pressure_cgs,temperature_k,eos)
    rho=np.asarray(density_cgs,dtype=float)
    if not np.all(np.isfinite(rho)) or np.any(rho<=0):
        raise ValueError("finite positive EOS density required")
    if eos=="research_fermi_gas" and (np.any(rho<1.) or np.any(rho>200.)):
        raise ValueError("hot Fermi EOS density domain 1..200 g/cm^3")
    value=(3-1.5*beta)*np.asarray(pressure_cgs,dtype=float)/rho
    if not np.all(np.isfinite(value)):
        raise ValueError("nonfinite internal energy")
    return value
