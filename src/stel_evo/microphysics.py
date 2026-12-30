"""Explicit, fully ionized, nonrelativistic ideal-gas microphysics (cgs).

The gas-pressure-only EOS is not a model for partial ionization, degeneracy,
radiation-pressure dominated material, or a composition-changing star.
"""
from dataclasses import dataclass
import math

K_B_CGS = 1.380649e-16
M_U_CGS = 1.66053906660e-24
G_CGS = 6.67430e-8
C_CGS = 2.99792458e10
SIGMA_SB_CGS = 5.670374419e-5
A_RAD_CGS = 4 * SIGMA_SB_CGS / C_CGS
SIGMA_T_CGS = 6.6524587321e-25


def positive(value, name):
    value = float(value)
    if not math.isfinite(value) or value <= 0:
        raise ValueError(f"{name} must be finite and positive")
    return value


def nonnegative(value, name):
    value = float(value)
    if not math.isfinite(value) or value < 0:
        raise ValueError(f"{name} must be finite and nonnegative")
    return value


@dataclass(frozen=True)
class Composition:
    """Mass fractions; metals approximated by ion + electron count per mass 1/2."""
    X: float
    Y: float
    Z: float

    def __post_init__(self):
        for name in ("X", "Y", "Z"):
            object.__setattr__(self, name, nonnegative(getattr(self, name), name))
        if not math.isclose(self.X + self.Y + self.Z, 1.0, rel_tol=0, abs_tol=1e-12):
            raise ValueError("X, Y, Z must sum to one")

    @property
    def mu(self):
        return 1.0 / (2 * self.X + 0.75 * self.Y + 0.5 * self.Z)


@dataclass(frozen=True)
class IdealGas:
    """Fully ionized fixed-composition gas; no photon/degeneracy pressure."""
    composition: Composition

    @property
    def gas_constant(self):
        return K_B_CGS / (self.composition.mu * M_U_CGS)

    @property
    def nabla_ad(self):
        return 0.4

    @property
    def gamma(self):
        return 5 / 3

    def pressure(self, density_cgs, temperature_k):
        return positive(self.gas_constant * positive(density_cgs, "density") *
                        positive(temperature_k, "temperature"), "pressure")

    def density(self, pressure_cgs, temperature_k):
        return positive(positive(pressure_cgs, "pressure") /
                        (self.gas_constant * positive(temperature_k, "temperature")),
                        "density")

    def internal_energy(self, temperature_k):
        """Specific translational energy, erg/g (excluding rest mass)."""
        return positive(1.5 * self.gas_constant * positive(temperature_k, "temperature"),
                        "specific internal energy")


@dataclass(frozen=True)
class LocalState:
    """State supplied to opacity/heating laws. These laws must not mutate state.

    All quantities in cgs, temperature in K; density is evaluated by the EOS.
    """
    radius_cm: float
    mass_g: float
    pressure_cgs: float
    temperature_k: float
    density_cgs: float
    composition: Composition


@dataclass(frozen=True)
class ConstantOpacity:
    kappa_cgs: float

    def __post_init__(self):
        object.__setattr__(self, "kappa_cgs", positive(self.kappa_cgs, "opacity"))

    def __call__(self, state: LocalState):
        return self.kappa_cgs


@dataclass(frozen=True)
class ElectronScattering:
    """Thomson opacity per mass; electron count for metals is Z/2."""
    def __call__(self, state: LocalState):
        x = state.composition.X
        return SIGMA_T_CGS / M_U_CGS * (1 + x) / 2


@dataclass(frozen=True)
class PowerLawOpacity:
    """Explicit analytic opacity, with dimensionless power-law ratios.

    No claim of validity outside the user's prescribed model. For example,
    a Kramers-like control has density exponent 1 and temperature exponent -3.5.
    """
    reference_cgs: float
    density_ref_cgs: float
    temperature_ref_k: float
    density_exponent: float
    temperature_exponent: float

    def __post_init__(self):
        for name in ("reference_cgs", "density_ref_cgs", "temperature_ref_k"):
            object.__setattr__(self, name, positive(getattr(self, name), name))
        for name in ("density_exponent", "temperature_exponent"):
            value = float(getattr(self, name))
            if not math.isfinite(value):
                raise ValueError(f"{name} must be finite")
            object.__setattr__(self, name, value)

    def __call__(self, state: LocalState):
        rho = positive(state.density_cgs, "density")
        t = positive(state.temperature_k, "temperature")
        return positive(self.reference_cgs * (rho / self.density_ref_cgs) **
                        self.density_exponent * (t / self.temperature_ref_k) **
                        self.temperature_exponent, "opacity")


@dataclass(frozen=True)
class ConstantHeating:
    """Prescribed net deposition (erg/g/s), not nuclear fusion."""
    epsilon_cgs: float

    def __post_init__(self):
        object.__setattr__(self, "epsilon_cgs",
                           nonnegative(self.epsilon_cgs, "heating"))

    def __call__(self, state: LocalState):
        return self.epsilon_cgs
