"""External Ferguson GS98 low-temperature radiative opacity and reference blend.

The blend uses an explicit smoothstep in log opacity, not MESA's production
interpolant. The two raw sources differ; only interpolation, not stellar
physics or cross-code opacity agreement, is verified here.
"""
import hashlib
import math
from pathlib import Path
import re

import numpy as np

from .microphysics import positive
from .opal_opacity import GS98Composition, OpalGS98, RadiativeOpacityPoint

FERGUSON_SHA256 = {
    "g98.0.02.tron": "373bf951712bfbd40171a39d11dfb2beafd7aee89ab3e7d1b928ab946cb2e9a5",
    "g98.1.02.tron": "04eae440ddc2ad243dc0ebeb1c85d555675c32afd429ceaafc8e50f2f8886fcc",
    "g98.2.02.tron": "2962e942d4dd34649ed6129951e19a4736683b2722ec91f99453b5df87974151",
    "g98.35.02.tron": "89e6f72886299b97e1f416ae6fe24cf7373b252abc044c3e4758c024fd296817",
    "g98.5.02.tron": "bd72846666fe6d029a52e25979979d67078c26df96432f5127224793128cf525",
    "g98.7.02.tron": "a7bb39edda0dc882a732668d0aa43477976735823dc9fa2a4ea88de56c7e10d6",
    "g98.8.02.tron": "857cd43306823d38e2567717d3ea3d364e03a483bf4d37a0d113be096a8b897f",
    "g98.9.02.tron": "db72da82612789dbb077e7a24c8233fb4ff700311595d6fe4373c65c083d34c5",
    "g98.95.02.tron": "2789528e2a985dfeb7985887efc272cedd1d85784d8f5ee5e2a7f81632983bce",
    "g98.98.02.tron": "4e0a5888710a15434b809308ac45b96adad365f7e7dbd030b7bce0a1378da30c",
}


class FergusonGS98(OpalGS98):
    """Use precisely the same log-space interpolation as the OPAL reader."""

    def __init__(self, directory):
        x, t, r, grids = [], None, None, []
        for filename, digest in FERGUSON_SHA256.items():
            raw = (Path(directory) / filename).read_bytes()
            if hashlib.sha256(raw).hexdigest() != digest:
                raise ValueError("unrecognized Ferguson source SHA256: " + filename)
            lines = raw.decode("ascii").splitlines()
            header = re.fullmatch(
                r"Grevesse & Sauval 1998 with X=\s*([\d.]+) and Z=\s*([\d.]+)", lines[0]
            )
            if header is None:
                raise ValueError("unexpected Ferguson composition header")
            xi, z = map(float, header.groups())
            if z != .02 or lines[3].split()[:2] != ["log", "T"]:
                raise ValueError("unexpected Ferguson source grid")
            ri = np.array(list(map(float, lines[3].split()[2:])))
            values = np.array([list(map(float, l.split())) for l in lines[4:] if l.strip()])
            values = values[::-1]
            ti = values[:, 0]
            if t is not None and (not np.array_equal(t, ti) or not np.array_equal(r, ri)):
                raise ValueError("inconsistent Ferguson axes")
            t, r = ti, ri
            x.append(xi)
            grids.append(values[:, 1:])
        if len(x) != 10 or len(t) != 85 or len(r) != 19:
            raise ValueError("unexpected Ferguson grid shape")
        self._axes = tuple(np.asarray(a, dtype=float) for a in (x, t, r))
        self._grid = np.asarray(grids, dtype=float)
        if any(np.any(np.diff(a) <= 0) for a in self._axes) or not np.all(np.isfinite(self._grid)):
            raise ValueError("invalid Ferguson coordinates or opacity")
        for a in (*self._axes, self._grid):
            a.setflags(write=False)


class BlendedGS98:
    """Research-only log-kappa blend on MESA's default logT interval.

    Both sources must be valid throughout the open overlap. Blend weights are
    quintic smoothstep; include the weight derivative in dln(kappa)/dln(T).
    Source trilinear slopes remain cell-local and can jump at source knots.
    """

    logt_low = 3.80
    logt_high = 3.88

    def __init__(self, low_directory, high_path):
        self.low = FergusonGS98(low_directory)
        self.high = OpalGS98(high_path)

    def evaluate(self, density_cgs, temperature_k, composition):
        if not isinstance(composition, GS98Composition):
            raise TypeError("explicit unchanged GS98 metal mixture required")
        t = math.log10(positive(temperature_k, "temperature"))
        if t <= self.logt_low:
            return self.low.evaluate(density_cgs, temperature_k, composition)
        if t >= self.logt_high:
            return self.high.evaluate(density_cgs, temperature_k, composition)
        a = self.low.evaluate(density_cgs, temperature_k, composition)
        b = self.high.evaluate(density_cgs, temperature_k, composition)
        u = (t-self.logt_low)/(self.logt_high-self.logt_low)
        w = u**3*(10-15*u+6*u*u)
        dw = 30*u*u*(1-u)**2/(self.logt_high-self.logt_low)
        delta = math.log10(b.kappa_cgs)-math.log10(a.kappa_cgs)
        return RadiativeOpacityPoint(
            10**(math.log10(a.kappa_cgs)+w*delta),
            (1-w)*a.dlnkappa_dlnrho+w*b.dlnkappa_dlnrho,
            (1-w)*a.dlnkappa_dlnT+w*b.dlnkappa_dlnT+dw*delta,
        )

    def __call__(self, state):
        return self.evaluate(state.density_cgs, state.temperature_k, state.composition).kappa_cgs
