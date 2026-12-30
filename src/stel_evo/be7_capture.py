"""Vescovi et al. (2019) tabulated Be7 electron-capture reference.

External CDS VizieR J/A+A/623/A126/rate7be; DOI 10.26093/cds/vizier.36230126.
Data are downloaded by the caller; not redistributed or silently fetched.
The authenticated numerical grid specifies a total capture probability per
Be7 nucleus in s^-1. It already depends on electron density/plasma state.
"""
from dataclasses import dataclass
import hashlib
import math
from pathlib import Path
import re

import numpy as np

SOURCE_URL = (
    "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?"
    "-source=J%2FA%2BA%2F623%2FA126%2Frate7be&-out.all&-out.max=unlimited"
)
TABLE_SHA256 = "db0cdd842b2099e737947de32a94842d89380a3b67ec50ba2e76be63afc59245"
_HEADER = "recno\tlog(rho/mue)\tlog(T)\tlog(r)"
_ROW = re.compile(r"\s*(\d+)\s+(-?\d+\.\d)\s+(-?\d+\.\d)\s+(-?\d+\.\d{3})\s*")
_T_AXIS = np.arange(40,91,dtype=float)/10
_D_AXIS = np.arange(-41,31,dtype=float)/10
for _axis in (_T_AXIS,_D_AXIS):
    _axis.setflags(write=False)


def _decode_tsv(text):
    """Validate grid shape/axes and compute canonical numeric digest.

    The timestamp and record numbering are transport metadata. Digest only
    exact physical axis/rate values, sorted by T then electron mass density,
    to make repeated retrievals reproducible. Refuse malformed/duplicate rows.
    """
    rows={}
    header=False
    for line in text.splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        if line.strip()==_HEADER:
            if header:
                raise ValueError("duplicate capture table header")
            header=True
            continue
        if not header:
            raise ValueError("missing Be7 capture table header")
        if line.strip().startswith("[-]") or re.fullmatch(r"[-\s]+",line):
            continue
        match=_ROW.fullmatch(line)
        if match is None:
            raise ValueError("malformed Be7 capture table row")
        _,ld,lt,lr=match.groups()
        d,t,r=round(float(ld)*10),round(float(lt)*10),float(lr)
        if not -41<=d<=30 or not 40<=t<=90 or (t,d) in rows:
            raise ValueError("invalid or duplicate Be7 capture table coordinate")
        rows[t,d]=r
    if len(rows)!=51*72:
        raise ValueError("incomplete Be7 capture table")
    canonical="".join(f"{d/10:.1f}\t{t/10:.1f}\t{rows[t,d]:.3f}\n"
                      for t in range(40,91) for d in range(-41,31))
    return np.array([rows[t,d] for t in range(40,91) for d in range(-41,31)]).reshape(51,72),hashlib.sha256(canonical.encode("ascii")).hexdigest()


@dataclass(frozen=True, slots=True, init=False, eq=False)
class Be7CaptureTable:
    """Exact versioned author tabulation, log-bilinear interpolation only.

    The numerical table's broad domain is not blanket physics certification.
    The H-burning caller still requires its stricter 5-40 MK, 1-200 g/cm^3
    domain, and no new permission for other reaction channels follows.
    """
    _values: np.ndarray
    _digest: str

    def __init__(self,path):
        values,digest=_decode_tsv(Path(path).read_text(encoding="utf-8"))
        if digest!=TABLE_SHA256:
            raise ValueError("Be7 capture table checksum mismatch")
        # Back with immutable bytes; a writeable flag cannot re-enable writes.
        object.__setattr__(self,"_values",np.frombuffer(values.tobytes(),dtype=values.dtype).reshape(values.shape))
        object.__setattr__(self,"_digest",digest)

    @property
    def sha256(self):
        return self._digest

    def rate(self,electron_mass_density_cgs,temperature_k):
        """Capture probability per Be7 nucleus, s^-1; first argument is rho*Ye."""
        d,t=map(float,(electron_mass_density_cgs,temperature_k))
        if not all(map(math.isfinite,(d,t))) or min(d,t)<=0:
            raise ValueError("invalid Be7 capture thermodynamic state")
        ld,lt=math.log10(d),math.log10(t)
        if not _D_AXIS[0]<=ld<=_D_AXIS[-1] or not _T_AXIS[0]<=lt<=_T_AXIS[-1]:
            raise ValueError("outside author Be7 capture table domain")
        # searchsorted uses the lower interval; equality at upper boundary is
        # deliberately evaluated using the last cell and unit weight.
        i=min(len(_T_AXIS)-2,max(0,int(np.searchsorted(_T_AXIS,lt,side="right"))-1))
        j=min(len(_D_AXIS)-2,max(0,int(np.searchsorted(_D_AXIS,ld,side="right"))-1))
        a=(lt-_T_AXIS[i])/(_T_AXIS[i+1]-_T_AXIS[i])
        b=(ld-_D_AXIS[j])/(_D_AXIS[j+1]-_D_AXIS[j])
        v=self._values
        log_rate=(1-a)*((1-b)*v[i,j]+b*v[i,j+1])+a*((1-b)*v[i+1,j]+b*v[i+1,j+1])
        return 10**float(log_rate)
