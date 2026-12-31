"""Opt-in sparse local FreeEOS table-builder research reference.

No MESA table or source is bundled, no default evolution coupling. The
composition is the MESA version-51 scaled-solar numerical convention,
not an exact physical isotope or evolving thermodynamic mixture.
"""
from dataclasses import dataclass
from hashlib import sha256
import json
import math
from pathlib import Path
from types import MappingProxyType
import numpy as np
from scipy.interpolate import CubicSpline

MESA_SOURCE_REVISION="c8c202662922a22b3efefa824473ad615c623afd"
MESA_OLD_PROFILE_REVISION="5c166bf174b477823a2ca0031c4f57210c8e67a8"
FREEEOS_NATIVE_ARCHIVE_SHA256="a0c323a8a735c899db5e71f0286ce82ba262cc56382f5eb0dbe8432dc5b041e9"
MESA_TABLE_ARCHIVE_LFS_OID="fb7aed3e88b3ed295630f3c3ec8133c19fd3b0cce0580011474f1e5510ee47c1"
MIXTURE_SHA256="bd62922804e073a2a410480994b8a28e85b0bc53e469729d6ed5136ea9da10a6"
CONVENTION="mesa-freeeos51-eos1-scaled-solar-numerical"
Q0,DQ,NQ=-10.09,.03,527
T0,DT,NT=2.1,.02,306
PADDING=6
CRAD=math.pi**2*(1.380649e-16)**4/(60*(6.62607015e-27/(2*math.pi))**3*(2.99792458e10)**2)*4/2.99792458e10
CGAS=1.380649e-16*6.02214076e23
METADATA={"schema_version":1,"mesa_source_revision":MESA_SOURCE_REVISION,"mesa_table_archive_lfs_oid":MESA_TABLE_ARCHIVE_LFS_OID,
          "freeeos_source_archive_sha256":FREEEOS_NATIVE_ARCHIVE_SHA256,"metal_pattern_sha256":MIXTURE_SHA256,
          "convention":CONVENTION,"padding":PADDING,"fields":["ln_Pgas","ln_E","ln_S","mu"]}


def _digest(s):
    return isinstance(s,str) and len(s)==64 and all(c in "0123456789abcdef" for c in s)


def _real(x):
    return isinstance(x,(int,float)) and not isinstance(x,bool) and math.isfinite(x)


@dataclass(frozen=True)
class MesaCoreComposition:
    """Explicit source X and Z (not isotope fractions); Y=1−X−Z."""
    X:float
    Z:float
    convention:str

    def __post_init__(self):
        if self.convention!=CONVENTION:raise ValueError("explicit numerical MESA EOS composition convention required")
        if not _real(self.X) or not _real(self.Z) or not (.29<=self.X<=.700000000001 and .019999999998<=self.Z<=.0206):
            raise ValueError("outside bounded mixed core X/Z domain")

    @property
    def Y(self):return 1-self.X-self.Z


@dataclass(frozen=True)
class MesaCorePoint:
    pressure_cgs:float
    gas_pressure_cgs:float
    energy_cgs:float
    entropy_cgs:float
    mu:float
    cv_cgs:float
    cp_cgs:float
    chi_rho:float
    chi_t:float
    gamma1:float
    nabla_ad:float
    maxwell_energy:float
    entropy_cv_relative:float
    maxwell_entropy:float


def _composition_weights(comp):
    # Original equal-spaced low-Z interior X axis. Independently express
    # MESA's blended pair of quadratic local fits by Lagrange weights.
    xs=np.arange(10,dtype=float)/10
    j=int(np.searchsorted(xs,comp.X,side="left")); ix=np.arange(j-2,j+2)
    if np.any((ix<0)|(ix>=len(xs))):raise ValueError("unsupported composition stencil")
    x=xs[ix];c=(comp.X-x[1])/(x[2]-x[1]);
    if not 0<=c<=1:raise ValueError("outside source X interval")
    def quad(a):
        return np.array([math.prod((comp.X-y)/(v-y) for k,y in enumerate(a) if i!=k) for i,v in enumerate(a)])
    xw=np.r_[(1-c)*quad(x[:3]),0.]+np.r_[0.,c*quad(x[1:])]
    zindex=0 if comp.Z<.02 else 1
    zw=(comp.Z-.02*zindex)/.02
    if not 0<=zw<=1:raise ValueError("outside source Z interval")
    out=tuple((zindex+iz,int(n),float(v*w)) for iz,w in enumerate((1-zw,zw)) for n,v in zip(ix,xw))
    if abs(sum(a for _,_,a in out)-1)>3e-15:raise ValueError("composition interpolation invariant")
    return out


def required_stencil(density_cgs,temperature_k,composition):
    """Return exact pad-6 source stencil, strict predeclared core bounds."""
    if not isinstance(composition,MesaCoreComposition):raise TypeError("MesaCoreComposition required")
    if not _real(density_cgs) or not _real(temperature_k) or min(density_cgs,temperature_k)<=0:raise ValueError("positive finite density and temperature required")
    r=math.log10(density_cgs);t=math.log10(temperature_k);q=r-2*t+12
    if not (-.25<=r<=2.3 and 6.5<=t<=7.3 and -1.25<=q<=-.18):raise ValueError("outside bounded source core thermodynamic domain")
    i=math.floor((q-Q0)/DQ);j=math.floor((t-T0)/DT)
    qi=tuple(range(i-PADDING,i+PADDING+2));ti=tuple(range(j-PADDING,j+PADDING+2))
    if qi[0]<0 or qi[-1]>=NQ or ti[0]<0 or ti[-1]>=NT:raise ValueError("source stencil outside original axes")
    return q,t,qi,ti,_composition_weights(composition)


def _node_key(v):
    if not isinstance(v,list) or len(v)!=4 or any(type(x) is not int for x in v):raise ValueError("invalid integer source node key")
    z,x,q,t=v
    if not (0<=z<=2 and 0<=x<=9 and 0<=q<NQ and 0<=t<NT):raise ValueError("source node index outside original stencil axes")
    return tuple(v)


def _spline(q,t,qi,ti,v):
    qs=Q0+np.asarray(qi)*DQ;ts=T0+np.asarray(ti)*DT
    if not qs[0]<q<qs[-1] or not ts[0]<t<ts[-1]:raise ValueError("outside local spline")
    # Independent reversed-axis piecewise polynomial implementation of
    # local not-a-knot tensor splines; not original global MESA coefficients.
    b=CubicSpline(ts,v,axis=1);a=CubicSpline(qs,b(t),axis=0)
    return a(q),a(q,1),CubicSpline(qs,b(t,1),axis=0)(q)


class MesaCoreReference:
    """Load exact external sparse generated data, refuse missing stencils.

    The explicit content hash is supplied by the caller, not by the data.
    This is intentionally not an EvolutionEOS or a public default route.
    """
    def __init__(self,path,expected_sha256):
        if not _digest(expected_sha256):raise ValueError("explicit exact external data SHA256 required")
        path=Path(path)
        if path.stat().st_size>64*1024*1024:raise ValueError("sparse core reference file too large")
        raw=path.read_bytes()
        if sha256(raw).hexdigest()!=expected_sha256:raise ValueError("external core source grid SHA256 mismatch")
        # Reject repeated JSON object keys before schema checks.
        def unique(pairs):
            d={}
            for key,v in pairs:
                if key in d:raise ValueError("duplicate external core grid object key")
                d[key]=v
            return d
        data=json.loads(raw,object_pairs_hook=unique)
        if not isinstance(data,dict) or set(data)!={"metadata","nodes"}:raise ValueError("invalid sparse grid schema")
        metadata=data["metadata"]
        if not isinstance(metadata,dict) or set(metadata)!=set(METADATA)|{"driver_sha256"} or not _digest(metadata.get("driver_sha256")):
            raise ValueError("invalid pinned source metadata")
        for key,value in METADATA.items():
            if type(metadata[key]) is not type(value) or metadata[key]!=value:raise ValueError("external grid source metadata mismatch: "+key)
        if not isinstance(data["nodes"],list) or not data["nodes"]:raise ValueError("empty sparse source grid")
        nodes={}
        for row in data["nodes"]:
            if not isinstance(row,list) or len(row)!=2:raise ValueError("invalid source grid row")
            key=_node_key(row[0]); vals=row[1]
            if key in nodes:raise ValueError("duplicate source grid node")
            if not isinstance(vals,list) or len(vals)!=4 or not all(_real(v) for v in vals) or vals[-1]<=0:
                raise ValueError("invalid source grid thermodynamic value")
            nodes[key]=tuple(vals)
        self._nodes=MappingProxyType(nodes)
        self.source_sha256=expected_sha256
        self.driver_sha256=metadata["driver_sha256"]

    @property
    def node_count(self):return len(self._nodes)

    def evaluate(self,density_cgs,temperature_k,composition):
        q,t,qi,ti,weights=required_stencil(density_cgs,temperature_k,composition)
        v=np.zeros(4);dq=np.zeros(4);dt=np.zeros(4)
        for z,x,w in weights:
            try: grid=np.asarray([[self._nodes[(z,x,i,j)] for j in ti] for i in qi])
            except KeyError as e:raise ValueError("required original source node missing; no fallback") from e
            a,b,c=_spline(q,t,qi,ti,grid);v+=w*a;dq+=w*b;dt+=w*c
        if not np.isfinite(np.r_[v,dq,dt]).all() or v[-1]<=0:raise ValueError("invalid interpolated state")
        try:pg,e,s=map(math.exp,v[:3]);pr=CRAD*temperature_k**4/3
        except OverflowError as exc:raise ValueError("interpolated thermodynamic overflow") from exc
        p=pg+pr;dlnd=dq/math.log(10);dlnT=(dt-2*dq)/math.log(10)
        cr=pg*dlnd[0]/p;ct=(pg*dlnT[0]+4*pr)/p
        cv=e*dlnT[1]/temperature_k
        if min(pg,e,s,p,cv,cr)<=0:raise ValueError("unstable/nonpositive source core state")
        cp=cv+p*ct*ct/(density_cgs*temperature_k*cr)
        g1=cr+ct*ct*p/(density_cgs*temperature_k*cv);ad=p*ct/(density_cgs*temperature_k*cr*cp)
        m1=abs(density_cgs*e*dlnd[1]/p-(1-ct));ec=abs(s*dlnT[2]/cv-1);m2=abs(-density_cgs*temperature_k*s*dlnd[2]/p-ct)
        values=(p,pg,e,s,v[-1],cv,cp,cr,ct,g1,ad,m1,ec,m2)
        if not all(math.isfinite(x) for x in values) or min(cp,g1,ad)<=0:raise ValueError("unstable/nonfinite derived core state")
        # Local function consistency is checked, not claimed global. Reject
        # grossly inconsistent interpolants rather than silently using them.
        if max(m1,ec,m2)>1e-3:raise ValueError("source-core thermodynamic consistency guard failed")
        return MesaCorePoint(*map(float,values))
