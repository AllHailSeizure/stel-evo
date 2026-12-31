"""Candidate cold hydrogen network, cgs; see docs/hydrogen-reference.md.

Numerical-domain validation deliberately does not certify physical rate
coverage; physical weak-rate, omitted-branch and screening gates are open.
"""
from dataclasses import dataclass
from importlib.resources import files
from collections import Counter
import json
import math

import numpy as np
from scipy.integrate import solve_ivp

from .microphysics import C_CGS, K_B_CGS, M_U_CGS
from .be7_capture import Be7CaptureTable
from .luna_carbon_rates import LunaCarbonRates

_DATA = json.loads(files("stel_evo").joinpath("hydrogen_rates.json").read_text(encoding="utf-8"))
SPECIES = tuple(x["name"] for x in _DATA["isotopes"])
A = np.array([x["A"] for x in _DATA["isotopes"]], dtype=float)
Z = np.array([x["Z"] for x in _DATA["isotopes"]], dtype=float)
MASS_EXCESS = np.array([x["atomic_mass_excess_mev"] for x in _DATA["isotopes"]])
REACTIONS = tuple(r["id"] for r in _DATA["reactions"])
Q_MEV = np.array([r["q_mev"] for r in _DATA["reactions"]])
NU_MEV = np.array([r["neutrino_mev"] for r in _DATA["reactions"]])
PP = np.array([r["group"] == "pp" for r in _DATA["reactions"]])
CAPTURE = np.array([r["weak"] == "capture" for r in _DATA["reactions"]])
_BE7_EC = REACTIONS.index("be7ec")
MEV_PER_MOL = 1.602176634e-6 * 6.02214076e23
E_ESU = 4.80320471257e-10
_R = np.zeros((len(REACTIONS), len(A)), dtype=int)
_S = np.zeros((len(A), len(REACTIONS)), dtype=int)
for j, reaction in enumerate(_DATA["reactions"]):
    for n, num in Counter(reaction["reactants"]).items():
        _R[j, SPECIES.index(n)] = num
        _S[SPECIES.index(n), j] -= num
    for n, num in Counter(reaction["products"]).items():
        _S[SPECIES.index(n), j] += num
_DENS_POWER = np.sum(_R, axis=1) - 1 + CAPTURE
_SYMMETRY = np.array([math.prod(math.factorial(int(n)) for n in x) for x in _R], dtype=float)
def _charge_pair_sum(reaction):
    # Classical Debye chemical-potential difference for charged reactants.
    # pep includes the captured electron: (+1,+1,-1) has pair sum -1.
    # The source Be7 capture fit already represents a plasma rate per electron
    # density; no extra unverified correction is applied to that channel.
    if reaction["id"] == "be7ec":
        return 0.
    charges=[Z[SPECIES.index(n)] for n in reaction["reactants"]]
    if reaction["weak"]=="capture":
        charges.append(-1.)
    return sum(a*b for i,a in enumerate(charges) for b in charges[i+1:])


_PAIR_CHARGE = np.array([_charge_pair_sum(r) for r in _DATA["reactions"]],dtype=float)
_COEFF = tuple(np.array([s["a"] for s in r["sets"]]) for r in _DATA["reactions"])
for _readonly in (A,Z,MASS_EXCESS,Q_MEV,NU_MEV,PP,CAPTURE,_R,_S,_DENS_POWER,_SYMMETRY,_PAIR_CHARGE,*_COEFF):
    _readonly.setflags(write=False)


class BurningError(RuntimeError):
    """An unsupported state or failed numerical step; no fallback."""


# Element identifiers are used only to validate explicit caller declarations.
_ELEMENT_SYMBOLS = ("h he li be b c n o f ne na mg al si p s cl ar k ca sc ti v cr mn fe co ni cu zn ga ge as se br kr rb sr y zr nb mo tc ru rh pd ag cd in sn sb te i xe cs ba la ce pr nd pm sm eu gd tb dy ho er tm yb lu hf ta w re os ir pt au hg tl pb bi po at rn fr ra ac th pa u np pu am cm bk cf es fm md no lr rf db sg bh hs mt ds rg cn nh fl mc lv ts og").split()
_ACTIVE_NUCLIDES = frozenset((int(a), int(z)) for a, z in zip(A, Z))


@dataclass(frozen=True)
class SpectatorIsotope:
    """Explicit fixed baryonic reservoir outside the candidate reaction graph.

    Declaring a spectator does not certify that its omitted reactions are
    negligible. Mass excess is the neutral atomic value in MeV; provenance is
    caller supplied. No automatic element lumping or abundance inference.
    """
    name: str
    A: int
    Z: int
    mass_excess_mev: float
    X: float
    provenance: str

    def __post_init__(self):
        if (type(self.A) is not int or type(self.Z) is not int
                or not 1 <= self.Z <= min(self.A, len(_ELEMENT_SYMBOLS))
                or not isinstance(self.name, str)
                or self.name != f"{_ELEMENT_SYMBOLS[self.Z-1]}{self.A}"
                or (self.A, self.Z) in _ACTIVE_NUCLIDES
                or isinstance(self.X, bool) or not math.isfinite(self.X) or self.X < 0
                or isinstance(self.mass_excess_mev, bool)
                or not math.isfinite(self.mass_excess_mev)
                or self.A+self.mass_excess_mev/(M_U_CGS*C_CGS**2/1.602176634e-6) <= 0
                or not isinstance(self.provenance, str) or not self.provenance.strip()):
            raise ValueError("invalid or reactive spectator isotope declaration")
        object.__setattr__(self,"X",float(self.X))
        object.__setattr__(self,"mass_excess_mev",float(self.mass_excess_mev))

    @property
    def Y(self):
        return self.X/self.A


@dataclass(frozen=True)
class Abundances:
    """Baryonic fractions: active SPECIES order plus explicit spectators."""
    X: tuple[float, ...]
    spectators: tuple[SpectatorIsotope, ...] = ()

    def __post_init__(self):
        values = np.asarray(self.X, dtype=float)
        spectators = tuple(self.spectators)
        if (any(not isinstance(sp, SpectatorIsotope) for sp in spectators)
                or len({sp.name for sp in spectators}) != len(spectators)):
            raise ValueError("unique explicit spectator isotopes required")
        if (values.shape != A.shape or not np.all(np.isfinite(values)) or np.any(values < 0)
                or abs(math.fsum((*values, *(sp.X for sp in spectators))) - 1.0) > 1e-10):
            raise ValueError("active and spectator mass fractions must be finite, nonnegative and sum to one")
        object.__setattr__(self, "X", tuple(float(x) for x in values))
        object.__setattr__(self, "spectators", spectators)

    @classmethod
    def from_mass_fractions(cls, values, *, spectators=()):
        if set(values) - set(SPECIES):
            raise ValueError("unknown isotope")
        return cls(tuple(values.get(n, 0.) for n in SPECIES), spectators)

    @property
    def Y(self):
        """Active network molar abundances only, per baryonic gram."""
        return np.asarray(self.X) / A

    @property
    def spectator_baryon_fraction(self):
        return math.fsum(sp.X for sp in self.spectators)

    @property
    def spectator_electron_fraction(self):
        return math.fsum(sp.Z*sp.Y for sp in self.spectators)

    @property
    def spectator_ion_charge2(self):
        return math.fsum(sp.Z**2*sp.Y for sp in self.spectators)

    @property
    def spectator_debye_moment(self):
        return self.spectator_electron_fraction+self.spectator_ion_charge2

    @property
    def ion_charge2(self):
        return float((Z*Z) @ self.Y)+self.spectator_ion_charge2

    @property
    def electron_fraction(self):
        return float(Z @ self.Y)+self.spectator_electron_fraction

    @property
    def mu(self):
        return 1. / (float((Z + 1.) @ self.Y)
                     +math.fsum((sp.Z+1)*sp.Y for sp in self.spectators))


def _temperature(t):
    t = float(t)
    if not math.isfinite(t) or not 5e6 <= t <= 4e7:
        raise ValueError("candidate rate domain 5e6 <= T <= 4e7 K")
    return t


def _density(rho):
    rho = float(rho)
    if not math.isfinite(rho) or not 1. <= rho <= 200.:
        raise ValueError("candidate rate domain 1 <= rho <= 200 g/cm^3")
    return rho


def coefficients(temperature_k, *, luna_carbon=None):
    """Bare rates; explicit LunaCarbonRates replaces only two carbon captures."""
    t9 = _temperature(temperature_k) * 1e-9
    features = np.array([1, 1/t9, t9**(-1/3), t9**(1/3), t9, t9**(5/3), math.log(t9)])
    result=np.array([np.exp(c @ features).sum() for c in _COEFF])
    if luna_carbon is not None:
        if not isinstance(luna_carbon,LunaCarbonRates):raise TypeError("explicit authenticated LunaCarbonRates required")
        c12,c13=luna_carbon.coefficients(temperature_k)
        result[REACTIONS.index("c12p")]=c12;result[REACTIONS.index("c13p")]=c13
    return result


def _weak_screen(rho, t, y, reachable=None, spectator_debye=0.):
    # Classical inverse Debye radius squared: 4 pi e^2/(kT)*(n_e+sum Z_i² n_i).
    inverse_debye = math.sqrt(4*math.pi*E_ESU**2*rho / (M_U_CGS*K_B_CGS*t) *
                              (float((Z + Z*Z) @ y)+spectator_debye))
    h = _PAIR_CHARGE * E_ESU**2 * inverse_debye / (K_B_CGS*t)
    # Require weak pair coupling for active channels only. Trial Newton
    # iterates may have slightly negative trace abundances.
    active = np.prod(np.where(_R > 0, y[None, :] ** _R, 1), axis=1) > 0
    if reachable is not None:
        active &= reachable
    if np.any(np.abs(h[active]) > .2):
        raise BurningError("weak Debye screening pair exponent magnitude exceeds 0.2")
    return np.exp(h)


def _flux(rate, rho, t, y, screen, reachable=None, be7_capture=None, *,
          spectator_ye=0., spectator_debye=0.):
    lam = rate * rho**_DENS_POWER / _SYMMETRY
    # Reaclib electron capture has an extra rho*Ye (already in density power).
    ye=float(Z @ y)+spectator_ye
    lam = np.where(CAPTURE, lam * ye, lam)
    # This externally supplied total probability is per Be7 nucleus; unlike
    # the REACLIB coefficient it already incorporates rho*Ye and the plasma
    # capture physics. Do not multiply the density factor again.
    if be7_capture is not None and (reachable is None or reachable[_BE7_EC]):
        lam[_BE7_EC]=be7_capture.rate(rho*ye,t)
    if screen == "weak_debye":
        lam *= _weak_screen(rho,t,y,reachable,spectator_debye)
    if reachable is not None:
        lam = np.where(reachable,lam,0.)
    return lam * np.prod(y[None,:] ** _R, axis=1)


@dataclass(frozen=True)
class ReactionState:
    flux: np.ndarray   # mol/g/s, one entry per REACTIONS
    dydt: np.ndarray   # mol/g/s, one entry per SPECIES
    gross_erg_g_s: float
    reaction_neutrino_erg_g_s: float
    heat_erg_g_s: float
    pp_heat_erg_g_s: float
    cno_heat_erg_g_s: float
    screening: str
    thermal_neutrino_erg_g_s: float | None = None
    provenance: str = "candidate-reaclib-20250330-ame2020; thermal neutrinos unsupported"
    be7_capture_sha256: str | None = None
    luna_carbon_sha256: str | None = None
    luna_carbon_bands: tuple[str,str] | None = None


def _screening(screen):
    if screen not in ("none", "weak_debye"):
        raise ValueError("choose explicit screening 'none' or 'weak_debye'")


def _capture_source(be7_capture):
    if be7_capture is not None and not isinstance(be7_capture,Be7CaptureTable):
        raise TypeError("be7_capture must be an authenticated Be7CaptureTable")
    return None if be7_capture is None else be7_capture.sha256


def _carbon_selection(luna_carbon,screening,be7_capture):
    if luna_carbon is None:return None,None
    if not isinstance(luna_carbon,LunaCarbonRates):raise TypeError("explicit authenticated LunaCarbonRates required")
    # Research contrast only: do not confound this isolated bare-source
    # comparison with a different screening or electron-capture convention.
    if screening!="none" or be7_capture is not None:
        raise ValueError("LUNA carbon research mode requires bare frozen weak rates and screening='none'")
    return luna_carbon.sha256,luna_carbon.bands


def evaluate(density_cgs, temperature_k, abundances, *, screening, be7_capture=None, luna_carbon=None):
    if not isinstance(abundances, Abundances):
        raise TypeError("abundances must be Abundances")
    _screening(screening)
    rho, t, y = _density(density_cgs), _temperature(temperature_k), abundances.Y
    capture_sha=_capture_source(be7_capture)
    carbon_sha,carbon_bands=_carbon_selection(luna_carbon,screening,be7_capture)
    rates=coefficients(t) if luna_carbon is None else coefficients(t,luna_carbon=luna_carbon)
    flux = _flux(rates,rho,t,y,screening,be7_capture=be7_capture,
                 spectator_ye=abundances.spectator_electron_fraction,
                 spectator_debye=abundances.spectator_debye_moment)
    rhs = _S @ flux
    heat = flux*(Q_MEV-NU_MEV)*MEV_PER_MOL
    if np.any(~np.isfinite(flux)) or np.any(flux < 0) or np.any(~np.isfinite(rhs)) or np.any(~np.isfinite(heat)):
        raise BurningError("invalid local rate")
    pp, cno = float(math.fsum(heat[PP])), float(math.fsum(heat[~PP]))
    return ReactionState(flux,rhs,float(flux @ Q_MEV*MEV_PER_MOL),
                         float(flux @ NU_MEV*MEV_PER_MOL),pp+cno,pp,cno,screening,
                         provenance=("candidate-reaclib-20250330-ame2020"
                                     + (" with Vescovi2019 Be7 table" if capture_sha else "")
                                     + (f"; LUNA2023 carbon captures {carbon_bands}, other rates/weak convention frozen" if carbon_sha else "")
                                     + ("; fixed spectator reservoir, omitted reactions unvalidated" if abundances.spectators else "")
                                     + "; thermal neutrinos unsupported"),
                         be7_capture_sha256=capture_sha,luna_carbon_sha256=carbon_sha,luna_carbon_bands=carbon_bands)


def _reachable_reactions(y0):
    """Graph reachability: absent catalyst families cannot be generated.

    Finite-difference Newton perturbations must not activate reactions which
    cannot physically occur from the supplied initial species.
    """
    present = y0 > 0
    while True:
        reachable = np.all((_R == 0) | present[None, :],axis=1)
        expanded = present | np.any(_S[:,reachable] > 0,axis=1)
        if np.array_equal(expanded,present):
            return reachable
        present=expanded

@dataclass(frozen=True)
class BurnStep:
    abundances: Abundances
    duration_s: float
    reaction_extent: np.ndarray
    gross_erg_g: float
    reaction_neutrino_erg_g: float
    heat_erg_g: float
    pp_heat_erg_g: float
    cno_heat_erg_g: float
    max_baryon_drift: float
    energy_residual: float
    accepted_steps: int
    attempts: int
    be7_capture_sha256: str | None = None
    luna_carbon_sha256: str | None = None
    luna_carbon_bands: tuple[str,str] | None = None


def burn(density_cgs, temperature_k, abundances, duration_s, *, screening,
         rtol=1e-8, atol=1e-22, method="BDF", max_retries=3, be7_capture=None, luna_carbon=None):
    """Constant thermodynamic state, stiff time integration; immutable input.

    Rejected solver trajectories never advance the public state. Rate
    polynomials are evaluated on internal trial values; all accepted states
    must be finite, nonnegative and satisfy baryon conservation. No clipping or
    renormalization. Integrated reaction extents record an independent ledger.
    """
    if not isinstance(abundances, Abundances):
        raise TypeError("abundances must be Abundances")
    _screening(screening)
    rho, t = _density(density_cgs), _temperature(temperature_k)
    duration = float(duration_s)
    if not math.isfinite(duration) or duration <= 0:
        raise ValueError("duration must be positive and finite")
    if method not in ("BDF","Radau") or not 1e-13 <= rtol <= 1e-3 or not 1e-30 <= atol <= 1e-10:
        raise ValueError("unsupported integration method or tolerance")
    if not isinstance(max_retries,int) or isinstance(max_retries,bool) or not 0 <= max_retries <= 5:
        raise ValueError("max_retries must be integer 0..5")
    capture_sha=_capture_source(be7_capture)
    carbon_sha,carbon_bands=_carbon_selection(luna_carbon,screening,be7_capture)
    y0=abundances.Y
    initial=np.r_[y0,np.zeros(len(REACTIONS))]
    rates=coefficients(t) if luna_carbon is None else coefficients(t,luna_carbon=luna_carbon)
    reachable=_reachable_reactions(y0)
    spectator_ye=abundances.spectator_electron_fraction
    spectator_debye=abundances.spectator_debye_moment
    spectator_baryons=abundances.spectator_baryon_fraction

    def rhs(_, state):
        f=_flux(rates,rho,t,state[:len(A)],screening,reachable,be7_capture,
                spectator_ye=spectator_ye,spectator_debye=spectator_debye)
        return np.r_[_S @ f,f]

    for attempt in range(max_retries+1):
        try:
            result=solve_ivp(rhs,(0.,duration),initial,method=method,
                             rtol=max(1e-13,rtol*10**(-attempt)),
                             atol=max(1e-30,atol*10**(-attempt)),
                             max_step=duration if not attempt else duration/(2**attempt*8))
        except (ValueError, FloatingPointError, OverflowError) as exc:
            raise BurningError("invalid trial integration") from exc
        y, extent=result.y[:len(A)],result.y[len(A):]
        drift=float(np.max(np.abs(A @ y + spectator_baryons - 1.)))
        if (not result.success or result.t[-1] != duration or not np.all(np.isfinite(result.y))
                or np.any(y<0) or np.any(extent<0) or drift>1e-10):
            continue
        end=y[:,-1]
        ext=extent[:,-1]
        gross=float(Q_MEV @ ext * MEV_PER_MOL)
        nu=float(NU_MEV @ ext * MEV_PER_MOL)
        pp=float((Q_MEV-NU_MEV)[PP] @ ext[PP] * MEV_PER_MOL)
        cno=float((Q_MEV-NU_MEV)[~PP] @ ext[~PP] * MEV_PER_MOL)
        mass_release=float(MASS_EXCESS @ (y0-end)*MEV_PER_MOL)
        residual=abs(gross-mass_release)/max(abs(gross),1e-12)
        # For tiny burn, mass balance loses precision subtracting unchanged
        # major species; report it without silently replacing the gross ledger.
        if gross>1e9 and residual>1e-5:
            continue
        return BurnStep(Abundances(tuple(end*A),abundances.spectators),duration,ext,gross,nu,gross-nu,pp,cno,
                        drift,residual,len(result.t)-1,attempt+1,capture_sha,carbon_sha,carbon_bands)
    raise BurningError("no admissible burn step after retries")


def mix_shells(mass_edges_g, mass_fractions, convective, *, uniform_spectators=()):
    """Instantaneous Schwarzschild mixing; uniform spectators are invariant."""
    edges=np.asarray(mass_edges_g,dtype=float)
    x=np.asarray(mass_fractions,dtype=float)
    mask=np.asarray(convective)
    if (edges.ndim!=1 or len(edges)<2 or not np.all(np.isfinite(edges)) or edges[0]!=0
        or np.any(np.diff(edges)<=0) or x.shape!=(len(edges)-1,len(A))
        or mask.shape!=(len(x),) or mask.dtype!=np.bool_):
        raise ValueError("invalid Lagrangian shell grid or convective mask")
    uniform_spectators=tuple(uniform_spectators)
    for row in x:
        Abundances(tuple(row),uniform_spectators)
    out=x.copy()
    dm=np.diff(edges)
    i=0
    while i<len(x):
        if not mask[i]:
            i+=1
            continue
        j=i+1
        while j<len(x) and mask[j]:
            j+=1
        out[i:j] = np.average(x[i:j],axis=0,weights=dm[i:j])
        i=j
    return out


def remap_shells(old_edges_g, mass_fractions, new_edges_g, *, uniform_spectators=()):
    """Conservative remapping; uniform spectators are invariant."""
    old=np.asarray(old_edges_g,dtype=float)
    new=np.asarray(new_edges_g,dtype=float)
    x=np.asarray(mass_fractions,dtype=float)
    if (old.ndim!=1 or new.ndim!=1 or len(old)<2 or len(new)<2
        or not np.all(np.isfinite(old)) or not np.all(np.isfinite(new))
        or old[0]!=0 or new[0]!=0 or old[-1]!=new[-1]
        or np.any(np.diff(old)<=0) or np.any(np.diff(new)<=0)
        or x.shape!=(len(old)-1,len(A))):
        raise ValueError("invalid or incompatible mass grids")
    uniform_spectators=tuple(uniform_spectators)
    for row in x:
        Abundances(tuple(row),uniform_spectators)
    out=np.empty((len(new)-1,len(A)))
    for i,(lo,hi) in enumerate(zip(new[:-1],new[1:])):
        overlap=np.maximum(0,np.minimum(old[1:],hi)-np.maximum(old[:-1],lo))
        out[i]=overlap @ x / (hi-lo)
    return out
