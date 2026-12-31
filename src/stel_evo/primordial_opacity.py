"""Genuine external Ferguson (2005) Z=0 H/He Rosseland mean tables.

Fixed elemental H/He composition only. No metal substitution, MESA
runtime equivalence, temperature extrapolation, or other opacity sources.
"""
from hashlib import sha256
import math
from pathlib import Path
import re
import tarfile

import numpy as np

from .microphysics import Composition,positive
from .opal_opacity import RadiativeOpacityPoint

ARCHIVE_SHA256="f8f840ce018215b93ba1e7168d8e2216fdbe93c6783a00d26a69a02bbafbfa19"
TABLE_HASHES={
    "g98.0.0.tron":"4ba3460bf6318034871f01eb77aaa371676536c5ccbfab60fb31824e57a0c459",
    "g98.1.0.tron":"8590a273460e5679fe158e2bdcdcbaadd3d19059693cacc8b088d3665bbdd303",
    "g98.2.0.tron":"41066b03539724609d9393995d3c125f998468518ef0dfa82f0590c7bfaa62b0",
    "g98.35.0.tron":"4f536db62bd9eb072c660fe954586e581f000dd1d202fe11949f87ae53ac9dbd",
    "g98.5.0.tron":"bec966da1b857c334725c12a61e4d91d0d16302678e7e50e5c4f25dc1884af4d",
    "g98.7.0.tron":"3e50c2f703dc5035f98a245d7302f05385c6de7ee8b993abec4d3704eb661db8",
    "g98.8.0.tron":"dcf427d9649ee33fc57bc302dff104262bbc8197ecae98c2bcdd829daffaa0b6",
    "g98.9.0.tron":"70821a365f1248657c6f506a19f9a9db342ee3f411432f7c0ac687e9261712ff",
    "g98.95.0.tron":"fdb7c3d28c58ba0672dca09601f26b4462336c6c7127ddbead875cca06aed28f",
    "g98.10.0.tron":"4fa67154294c03b9a5fae585ab4b3720b2467721bcada095655e1d8553def434",
}


def parse_table(raw):
    """Original fixed-width ASCII: 6-character T, 19 seven-character values."""
    lines=raw.decode("ascii").splitlines()
    header=re.fullmatch(r"Grevesse & Sauval 1998 with X=\s*([\d.]+) and Z=\s*([\d.]+)",lines[0])
    if not header or float(header.group(2))!=0 or lines[3].split()[:2]!=["log","T"]:
        raise ValueError("Ferguson source is not a Z=0 H/He table")
    r=np.array([float(v) for v in lines[3].split()[2:]])
    rows=[]
    for line in lines[4:]:
        if not line.strip():continue
        if len(line)!=139:raise ValueError("Ferguson fixed width changed")
        rows.append([float(line[:6])]+[float(line[k:k+7]) for k in range(6,139,7)])
    grid=np.asarray(rows[::-1])
    if grid.shape!=(85,20) or r.shape!=(19,) or not np.isfinite(grid).all():
        raise ValueError("Ferguson source grid changed")
    t=grid[:,0]
    if np.any(np.diff(t)<=0) or np.any(np.diff(r)<=0):raise ValueError("Ferguson axes must increase")
    return float(header.group(1)),t,r,grid[:,1:]


class PrimordialFerguson:
    """Trilinear log10 kappa, explicit fixed X+Y=1 and Z=0."""
    def __init__(self,archive):
        path=Path(archive)
        if sha256(path.read_bytes()).hexdigest()!=ARCHIVE_SHA256:
            raise ValueError("primordial opacity source archive SHA256 mismatch")
        x=[]; gr=[]; t=r=None
        with tarfile.open(path,"r:gz") as f:
            for name,digest in TABLE_HASHES.items():
                member=f.getmember(name)
                if not member.isfile() or member.size!=12144:raise ValueError("unexpected opacity member")
                raw=f.extractfile(member).read()
                if sha256(raw).hexdigest()!=digest:raise ValueError("opacity table SHA256 mismatch")
                xi,ti,ri,gi=parse_table(raw)
                if t is not None and (not np.array_equal(t,ti) or not np.array_equal(r,ri)):
                    raise ValueError("inconsistent primordial axes")
                t,r=ti,ri;x.append(xi);gr.append(gi)
        if not np.array_equal(x,[0,.1,.2,.35,.5,.7,.8,.9,.95,1.]):
            raise ValueError("unexpected primordial composition axis")
        self.axes=tuple(np.asarray(v) for v in (x,t,r))
        self.grid=np.asarray(gr)
        for v in (*self.axes,self.grid):v.setflags(write=False)

    def evaluate(self,rho,t,composition):
        if not isinstance(composition,Composition) or composition.Z!=0 or abs(composition.X+composition.Y-1)>1e-12:
            raise ValueError("explicit fixed primordial H/He composition, Z=0 required")
        lt=math.log10(positive(t,"temperature"));lr=math.log10(positive(rho,"density"))-3*lt+18
        idx=[];weight=[]
        for axis,v in zip(self.axes,(composition.X,lt,lr)):
            # Floating conversion of exact tabulated physical boundaries may
            # differ by a few ulps; reject anything more, do not extrapolate.
            eps=8*np.finfo(float).eps*max(1.,abs(v),abs(axis[0]),abs(axis[-1]))
            if v<axis[0]-eps or v>axis[-1]+eps:raise ValueError("outside primordial source domain")
            v=min(axis[-1],max(axis[0],v))
            i=min(len(axis)-2,np.searchsorted(axis,v,side="right")-1)
            idx.append(i);weight.append((v-axis[i])/(axis[i+1]-axis[i]))
        i,j,k=idx;a,b,c=weight
        cube=self.grid[i:i+2,j:j+2,k:k+2]
        if not np.isfinite(cube).all():raise ValueError("unsupported primordial opacity source cell")
        p=(1-a)*cube[0]+a*cube[1]; q=(1-b)*p[0]+b*p[1]
        value=(1-c)*q[0]+c*q[1]
        dr=(q[1]-q[0])/(self.axes[2][k+1]-self.axes[2][k])
        dt=np.dot(p[1]-p[0],[1-c,c])/(self.axes[1][j+1]-self.axes[1][j])
        return RadiativeOpacityPoint(10**float(value),float(dr),float(dt-3*dr))
