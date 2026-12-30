"""Bounded, externally supplied OPAL GS98 radiative Rosseland opacity.

No raw tables shipped, extrapolated, gap-filled, or silently applied to an
isotope mixture. This is linear interpolation of source tabulations, not
MESA's opacity implementation or a thermodynamic EOS.
"""
from dataclasses import dataclass
import hashlib
import math
from pathlib import Path
import re

import numpy as np

from .microphysics import Composition, positive

SOURCE_SHA256 = "dbb0ebb9a231e30201f7347f2033c72783ed8acc1f6abcaa57bb89f2df0b2ca3"


@dataclass(frozen=True)
class GS98Composition(Composition):
    """Explicit assertion of the unchanged GS98 scaled-solar metal mixture."""

    def __post_init__(self):
        super().__post_init__()
        if not math.isclose(self.Z, 0.02, rel_tol=0, abs_tol=1e-12):
            raise ValueError("this table requires GS98 Z=0.02")


@dataclass(frozen=True)
class RadiativeOpacityPoint:
    kappa_cgs: float
    dlnkappa_dlnrho: float
    dlnkappa_dlnT: float


class OpalGS98:
    """Log-space OPAL opacity; X-linear at fixed Z=0.02.

    All eight cell corners must exist, even at an exact axis boundary.
    Slopes are cell-local, with right-sided interior and left-sided final
    boundary convention. No guarantee of continuous slopes across cells.
    """

    def __init__(self, path):
        raw = Path(path).read_bytes()
        if hashlib.sha256(raw).hexdigest() != SOURCE_SHA256:
            raise ValueError("unrecognized OPAL GS98 source SHA256")
        x, t, r, grid = self._parse(raw)
        self._axes = tuple(np.asarray(a, dtype=float) for a in (x, t, r))
        self._grid = np.asarray(grid, dtype=float)
        for array in (*self._axes, self._grid):
            array.setflags(write=False)

    @staticmethod
    def _parse(raw):
        lines = raw.decode("ascii").splitlines()
        x, tables = [], []
        t = r = None
        pattern = re.compile(r"X=([\d.]+) Y=([\d.]+) Z=([\d.]+)")
        for i, line in enumerate(lines):
            if not line.startswith("TABLE #"):
                continue
            match = pattern.search(line)
            if match is None:
                raise ValueError("invalid OPAL header")
            xi, yi, zi = map(float, match.groups())
            if zi != 0.02:
                continue
            if abs(xi + yi + zi - 1) > 1e-10:
                raise ValueError("invalid source composition")
            fields = lines[i + 4].split()
            if fields[0] != "logT":
                raise ValueError("invalid OPAL coordinate header")
            ri = np.array(fields[1:], dtype=float)
            ti, vals = [], []
            for row in lines[i + 6:i + 76]:
                # OPAL uses 9.999 to mark internal missing entries and
                # drops trailing unavailable high-R cells from hot rows.
                fields = row.split()
                ti.append(float(fields[0]))
                values = [float(v) if v != "9.999" else math.nan for v in fields[1:]]
                if len(values) > len(ri):
                    raise ValueError("invalid OPAL row length")
                vals.append(values + [math.nan] * (len(ri) - len(values)))
            if t is not None and (not np.array_equal(t, ti) or not np.array_equal(r, ri)):
                raise ValueError("inconsistent OPAL axes")
            t, r = ti, ri
            x.append(xi)
            tables.append(vals)
        if len(x) != 10 or len(t) != 70 or len(r) != 19:
            raise ValueError("unexpected OPAL grid shape")
        if any(np.any(np.diff(axis) <= 0) for axis in (x, t, r)):
            raise ValueError("non-increasing OPAL axes")
        return x, t, r, tables

    @staticmethod
    def _cell(axis, point):
        if point < axis[0] or point > axis[-1]:
            raise ValueError("outside OPAL source coordinate domain")
        i = min(len(axis)-2, np.searchsorted(axis, point, side="right")-1)
        return i, (point-axis[i])/(axis[i+1]-axis[i])

    def evaluate(self, density_cgs, temperature_k, composition):
        if not isinstance(composition, GS98Composition):
            raise TypeError("explicit unchanged GS98 metal mixture required")
        logt = math.log10(positive(temperature_k, "temperature"))
        logr = math.log10(positive(density_cgs, "density")) - 3*logt + 18
        query = composition.X, logt, logr
        (ix, wx), (it, wt), (ir, wr) = (
            self._cell(axis, point) for axis, point in zip(self._axes, query))
        cube = self._grid[ix:ix+2, it:it+2, ir:ir+2]
        if not np.all(np.isfinite(cube)):
            raise ValueError("OPAL interpolation cell contains unsupported source points")
        # Interpolate X, then log(T), then log(R). Differentiate the exact
        # interpolant in physical coordinates, holding composition fixed.
        plane = (1-wx)*cube[0] + wx*cube[1]
        a = (1-wt)*plane[0] + wt*plane[1]
        value = (1-wr)*a[0] + wr*a[1]
        d_t = np.dot(plane[1]-plane[0], [1-wr, wr]) / np.diff(self._axes[1][it:it+2])[0]
        d_r = (a[1]-a[0]) / np.diff(self._axes[2][ir:ir+2])[0]
        return RadiativeOpacityPoint(10**float(value), float(d_r), float(d_t-3*d_r))

    def __call__(self, state):
        return self.evaluate(state.density_cgs, state.temperature_k,
                             state.composition).kappa_cgs
