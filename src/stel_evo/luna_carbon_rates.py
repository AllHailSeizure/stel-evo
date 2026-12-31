"""Explicit authenticated LUNA 2023 evaluated C12/C13 bare-rate subset.

No bundled third-party table, no automatic retrieval or default selection.
Callers supply the canonical artifact from the exact-source audit script.
This is a local mixed-source experiment; all other frozen rates, weak
conventions and Q values remain unchanged in hydrogen.py.
"""
from dataclasses import dataclass
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from scipy.interpolate import PchipInterpolator

SOURCE_URL='https://arxiv.org/pdf/2308.16098v1'
SOURCE_SHA256='3d97c43496cf2ccb5ba9e4e81691b2e1570a91efa5676b8ca1a80df86a38eb26'
TABLE_SHA256='f347faf824fa6c35c6433d480d11147b2c052d0f822295360cdb5e754fa0fc86'
TABLE_BYTES=2025
_NODES=(7000000.,8000000.,9000000.,10000000.,11000000.,12000000.,13000000.,14000000.,15000000.,16000000.,18000000.,20000000.,25000000.,30000000.,40000000.)
_BANDS=('low','median','high')


@dataclass(frozen=True,init=False)
class LunaCarbonRates:
    """Authenticated explicit bands for the two carbon captures, no extrapolation."""
    c12_band: str
    c13_band: str
    sha256: str
    _tables: tuple

    def __init__(self,data:bytes,*,c12_band:str,c13_band:str):
        if type(data) is not bytes or len(data)!=TABLE_BYTES or hashlib.sha256(data).hexdigest()!=TABLE_SHA256:
            raise ValueError('LUNA table artifact exact SHA256/length mismatch')
        if type(c12_band) is not str or type(c13_band) is not str or c12_band not in _BANDS or c13_band not in _BANDS:
            raise ValueError('explicit low, median or high band required for each carbon rate')
        p=json.loads(data.decode('ascii'))
        expected=dict(schema_version=1,source_url=SOURCE_URL,source_sha256=SOURCE_SHA256,
                      temperature_unit='K',rate_unit='cm^3 s^-1 mol^-1',columns=['temperature_k',*_BANDS])
        if set(p)!=set(expected)|{'tables'} or any(p[k]!=v for k,v in expected.items()) or set(p['tables'])!={'c12p','c13p'}:
            raise ValueError('LUNA table schema, provenance or units mismatch')
        rows=[]
        for name,band in [('c12p',c12_band),('c13p',c13_band)]:
            a=np.array(p['tables'][name],dtype=float)
            if (a.shape!=(len(_NODES),4) or not np.array_equal(a[:,0],_NODES) or not np.isfinite(a).all()
                    or np.any(a<=0) or np.any(np.diff(a[:,1:],axis=0)<=0) or np.any(np.diff(a[:,1:],axis=1)<=0)):
                raise ValueError('invalid LUNA table nodes or rate bounds')
            rows.append(tuple(float(v) for v in a[:,1+_BANDS.index(band)]))
        object.__setattr__(self,'c12_band',c12_band);object.__setattr__(self,'c13_band',c13_band)
        object.__setattr__(self,'sha256',TABLE_SHA256);object.__setattr__(self,'_tables',tuple(rows))

    @classmethod
    def from_file(cls,path,*,c12_band,c13_band):
        return cls(Path(path).read_bytes(),c12_band=c12_band,c13_band=c13_band)

    @property
    def bands(self):return self.c12_band,self.c13_band

    def coefficients(self,temperature_k):
        """Return (C12p,C13p) cm³ s⁻¹ mol⁻¹, explicitly chosen bands."""
        t=float(temperature_k)
        if not math.isfinite(t) or not _NODES[0]<=t<=_NODES[-1]:
            raise ValueError('LUNA carbon temperature domain 7..40 MK; no extrapolation')
        if t in _NODES:
            i=_NODES.index(t);return tuple(row[i] for row in self._tables)
        t9=np.array(_NODES)/1e9;z=t9**(-1/3);q=t/1e9
        result=[]
        for row in self._tables:
            a=np.log(row)+2/3*np.log(t9)
            fit=PchipInterpolator(z[::-1],a[::-1],extrapolate=False)
            result.append(math.exp(float(fit(q**(-1/3)))-2/3*math.log(q)))
        if not all(math.isfinite(v) and v>0 for v in result):raise ValueError('nonfinite LUNA rate interpolation')
        return tuple(result)
