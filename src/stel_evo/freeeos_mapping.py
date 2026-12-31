"""Frozen-composition research mapping to the external FreeEOS 2.2.1 interface.

Not an EOS implementation or an evolution route. The network uses baryonic
mass fractions; the independent evaluator uses elemental moles per atomic
reference gram. Some actual network elements are absent from its interface.
"""
from dataclasses import dataclass, field
import math

from .hydrogen import A,Z,MASS_EXCESS,SPECIES,Abundances
from .microphysics import M_U_CGS,C_CGS,positive

# Exact order specified in upstream FreeEOS 2.2.1 free_eos.f.
ELEMENTS=("H","He","C","N","O","Ne","Na","Mg","Al","Si","P","S",
          "Cl","Ar","Ca","Ti","Cr","Mn","Fe","Ni")
CHARGES=(1,2,6,7,8,10,11,12,13,14,15,16,17,18,20,22,24,25,26,28)
AMU_MEV=M_U_CGS*C_CGS**2/1.602176634e-6
# Neutral atomic masses, in u, from the pinned AME2020 network inputs.
ATOMIC_MASS_U=tuple(float(a+m/AMU_MEV) for a,m in zip(A,MASS_EXCESS))


def unsupported_inventory(abundances):
    """Positive baryonic mass fractions of species missing from this EOS."""
    if not isinstance(abundances,Abundances):
        raise TypeError("Abundances required")
    missing={name:x for name,z,x in zip(SPECIES,Z,abundances.X)
             if int(z) not in CHARGES and x>0}
    missing.update({sp.name:sp.X for sp in abundances.spectators
                    if sp.Z not in CHARGES and sp.X>0})
    return missing


@dataclass(frozen=True)
class FrozenFreeEosMixture:
    """Exact supported elemental mapping, with neutral atomic mass basis.

    The correction C = mass per baryon in u is constant only for a frozen
    mixture. Neither the nuclear energy reference nor its changing-
    composition derivative is defined by this mapping. FreeEOS uses older
    physical constants; the input eps follows its documented convention.
    No unrepresented trace species are dropped, lumped, or renormalized.
    """
    abundances: Abundances
    atomic_mass_factor: float=field(init=False)
    eps: tuple[float,...]=field(init=False)

    def __post_init__(self):
        missing=unsupported_inventory(self.abundances)
        if missing:
            raise ValueError("FreeEOS lacks network elements: "+", ".join(missing))
        y=self.abundances.Y
        spectators=self.abundances.spectators
        factor=math.fsum([float(a*b) for a,b in zip(y,ATOMIC_MASS_U)]
                         +[sp.Y*(sp.A+sp.mass_excess_mev/AMU_MEV) for sp in spectators])
        if not math.isfinite(factor) or factor<=0:
            raise ValueError("invalid atomic mass correction")
        eps=tuple(math.fsum([float(v) for z,v in zip(Z,y) if int(z)==charge]
                            +[sp.Y for sp in spectators if sp.Z==charge])/factor
                  for charge in CHARGES)
        object.__setattr__(self,"atomic_mass_factor",factor)
        object.__setattr__(self,"eps",eps)

    def density_to_atomic_reference(self,baryonic_density_cgs):
        """Neutral atomic reference mass per volume, not total mass-energy."""
        return positive(positive(baryonic_density_cgs,"baryonic density")*self.atomic_mass_factor,
                        "atomic density")

    def density_to_baryonic(self,atomic_density_cgs):
        return positive(positive(atomic_density_cgs,"atomic density")/self.atomic_mass_factor,
                        "baryonic density")

    def specific_to_baryonic(self,per_atomic_gram):
        """Scale signed specific energy, entropy, or Cv at fixed composition."""
        v=float(per_atomic_gram)*self.atomic_mass_factor
        if not math.isfinite(v):
            raise ValueError("nonfinite converted specific quantity")
        return v

    def specific_density_derivative_to_baryonic(self,d_specific_d_atomic_density):
        """Fixed-mixture chain rule for d(specific quantity)/d(density)."""
        v=float(d_specific_d_atomic_density)*self.atomic_mass_factor**2
        if not math.isfinite(v):
            raise ValueError("nonfinite converted density derivative")
        return v
