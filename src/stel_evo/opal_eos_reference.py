"""Exact-node, gas-only OPAL EOS5 external reference; not a solver EOS.

The source's C/N/O/Ne mixture is not GS98 and is not our evolving isotope
network. Do not interpolate these independently tabulated quantities and
assume thermodynamic consistency. Raw energy convention: zero at T=0 as
documented by the pinned OPAL author interpolation source in MESA 26.4.1.
"""
from dataclasses import dataclass
import hashlib
import math
from pathlib import Path
import re

import numpy as np

SOURCE_SHA256 = "3e4611f1482d97745ca19616c2be96bc940ab84e873fbb8eb96973e4e21c3eac"
# OPAL opal_core.f gmass, MESA 26.4.1; number shares within the metal pool.
METAL_NUMBER_SHARES = (.247137766, .0620782, .52837118, .1624188)
METAL_ATOMIC_MASSES = (12.011, 14.0067, 15.9994, 20.179)
METAL_ELEMENTS = ("C", "N", "O", "Ne")
OPAL_R = 83.14510e6  # cgs, author source aprop in Mb cm3 per T6


def metal_mass_shares():
    raw = [n*m for n,m in zip(METAL_NUMBER_SHARES, METAL_ATOMIC_MASSES)]
    return dict(zip(METAL_ELEMENTS, (a/sum(raw) for a in raw)))


@dataclass(frozen=True)
class OpalEosComposition:
    x: float
    z: float
    moles: float
    ion_mass: float
    ground_field: float


@dataclass(frozen=True)
class OpalEosNode:
    composition: OpalEosComposition
    density_cgs: float
    temperature_k: float
    mean_molecular_weight: float
    electron_density_cgs: float
    pressure_cgs: float
    energy_erg_g: float
    entropy_erg_g_k: float
    denergy_drho: float
    cv_erg_g_k: float
    chi_rho: float
    chi_t: float
    gamma1: float
    gamma2_over_gamma2_minus1: float

    @property
    def nabla_ad(self):
        return 1/self.gamma2_over_gamma2_minus1

    @property
    def maxwell_residual(self):
        """Fixed-composition identity, normalized to gas pressure."""
        return self.density_cgs**2*self.denergy_drho/self.pressure_cgs - (1-self.chi_t)

    @property
    def gamma1_identity(self):
        return self.chi_rho+self.chi_t**2*self.pressure_cgs/(
            self.density_cgs*self.temperature_k*self.cv_erg_g_k)

    @classmethod
    def from_raw(cls, composition, density_cgs, fields):
        t6, mu, logne, pscale, escale, sscale, dedrho, cvscale, chir, chit, gamma1, g2 = fields
        return cls(composition, density_cgs, t6*1e6, mu, 10**logne,
                   pscale*t6*density_cgs*1e12, escale*t6*1e12, sscale*1e6,
                   dedrho*1e12, cvscale*OPAL_R*composition.moles/composition.ion_mass,
                   chir, chit, gamma1, g2)


class OpalEosReference:
    """Read authenticated EOS5_data_02z and expose exact raw table nodes only.

    Input is the unmodified external member, not the MESA processed EOS
    tables. There is no call into structure/evolution, no interpolation and
    no radiation correction or extrapolation.
    """
    _header = re.compile(
        r" X=\s*([\d.]+) Z=\s*([\d.]+).*?moles=\s*([\d.]+)"
        r".*?mass/mole\(ion\)=\s*([\d.]+).*?eground=\s*([-\d.]+)"
    )
    _density = re.compile(
        r"^\s*(\d+)\s+(\d+)\s+[\d.]+\s+[\d.]+\s+density\(g/cc\)=\s*([\d.E+-]+)"
    )

    def __init__(self, source):
        raw = Path(source).read_bytes()
        if hashlib.sha256(raw).hexdigest() != SOURCE_SHA256:
            raise ValueError("unrecognized OPAL EOS5 source SHA256")
        lines = raw.decode("ascii").splitlines()
        compositions, blocks = [], []
        for i,line in enumerate(lines):
            h = self._header.match(line)
            if h:
                compositions.append(OpalEosComposition(*map(float,h.groups())))
                blocks.append([])
                continue
            d = self._density.match(line)
            if d is None:
                continue
            row, n, rho = int(d[1]), int(d[2]), float(d[3])
            if not blocks or row != len(blocks[-1])+1 or not math.isfinite(rho) or rho <= 0:
                raise ValueError("invalid OPAL EOS5 density block")
            a = np.asarray([list(map(float,l.split())) for l in lines[i+3:i+3+n]])
            if a.shape != (n,12) or not np.all(np.isfinite(a)) or np.any(np.diff(a[:,0])>=0):
                raise ValueError("invalid OPAL EOS5 temperature block")
            if np.any(a[:,[0,1,3,7,8,10,11]]<=0):
                raise ValueError("nonphysical OPAL EOS5 block values")
            a.setflags(write=False)
            blocks[-1].append((rho,a))
        if tuple(c.x for c in compositions)!=(0.,.2,.4,.6,.8) or any(c.z!=.02 for c in compositions):
            raise ValueError("unexpected OPAL EOS5 composition nodes")
        if any(len(b)!=169 or sum(len(a) for _,a in b)!=23488 for b in blocks):
            raise ValueError("unexpected OPAL EOS5 grid size")
        if any(np.any(np.diff([rho for rho,_ in b])<=0) for b in blocks):
            raise ValueError("invalid OPAL EOS5 density ordering")
        self.compositions = tuple(compositions)
        self._blocks = tuple(tuple(b) for b in blocks)

    def blocks(self):
        """Yield immutable source blocks indexed by exact source composition."""
        for comp,block in zip(self.compositions,self._blocks):
            for rho,raw in block:
                yield tuple(OpalEosNode.from_raw(comp,rho,row) for row in raw)

