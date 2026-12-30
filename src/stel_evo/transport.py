"""Diffusion and the efficient-convection limit for homogeneous composition."""
from dataclasses import dataclass
import math

from .microphysics import A_RAD_CGS, C_CGS, G_CGS, positive, nonnegative


def radiative_temperature_derivative(radius_cm, density_cgs, temperature_k,
                                      luminosity_erg_s, opacity_cgs):
    """dT/dr actual when all luminosity is carried by diffusion (K/cm)."""
    r = positive(radius_cm, "radius")
    rho = positive(density_cgs, "density")
    t = positive(temperature_k, "temperature")
    lum = nonnegative(luminosity_erg_s, "luminosity")
    kappa = positive(opacity_cgs, "opacity")
    return -3 * kappa * rho * lum / (16 * math.pi * A_RAD_CGS * C_CGS * r*r * t**3)


def radiative_gradient(pressure_cgs, temperature_k, luminosity_per_mass,
                        opacity_cgs):
    """d ln(T)/d ln(P) needed if radiation carries all the luminosity.

    Supply L/m (erg/g/s), including its regular central limit epsilon_c.
    """
    p = positive(pressure_cgs, "pressure")
    t = positive(temperature_k, "temperature")
    lm = nonnegative(luminosity_per_mass, "luminosity per mass")
    kappa = positive(opacity_cgs, "opacity")
    return nonnegative(3 * kappa * p * lm /
                       (16 * math.pi * A_RAD_CGS * C_CGS * G_CGS * t**4),
                       "radiative gradient")


@dataclass(frozen=True)
class Transport:
    nabla: float
    convective: bool
    radiative_fraction: float
    convective_fraction: float


def efficient_transport(nabla_rad, nabla_ad):
    """Schwarzschild criterion and perfectly efficient convection.

    For zero luminosity radiative_fraction=1 by convention; both fluxes zero.
    No superadiabatic MLT, overshoot or composition mixing is represented.
    """
    rad = nonnegative(nabla_rad, "radiative gradient")
    ad = positive(nabla_ad, "adiabatic gradient")
    convective = rad > ad
    frad = ad / rad if convective else 1.0
    return Transport(min(rad, ad), convective, frad, 1 - frad)
