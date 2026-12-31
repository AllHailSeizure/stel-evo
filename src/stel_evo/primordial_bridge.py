"""Bounded research-only primordial EOS/opacity bridge, not a stellar EOS.

A quintic weight blends one Helmholtz potential, never independent P/U.
Both original EOS references must admit the narrow fixed-composition
overlap and agree within a declared numerical comparison guard.
"""
from dataclasses import dataclass
from hashlib import sha256
import math
from pathlib import Path
import re

import numpy as np
from .microphysics import Composition, K_B_CGS as K, M_U_CGS as MU
from .molecular_reference import evaluate_molecular_hhe, MolecularPartitions, SOURCE_HASHES, E2
from .ionization_reference import evaluate_ideal_hhe
from .primordial_opacity import PrimordialFerguson
from .opal_opacity import RadiativeOpacityPoint

OPAL_SHA256="8c69ef83dd70936a3df4cd87375309bf90e92c8c48515583f4f16de5dac95053"
OPAL_MD5="32c29813fda00e37fc2411d3cd6cb1f6"
X=.725;Y=.275
RHO_MIN=1e-10;RHO_MAX=1e-8
T_MIN=4300.;T_MAX=20500.
LOGT_LO=3.80;LOGT_HI=3.88
T_LO=10**LOGT_LO;T_HI=10**LOGT_HI
OVERLAP_TOL=1e-3


class PrimordialOPAL(PrimordialFerguson):
    """Genuine GN93 Type I Z=0 H/He; not a nonzero-Z GS98 source."""
    def __init__(self,path):
        raw=Path(path).read_bytes()
        if sha256(raw).hexdigest()!=OPAL_SHA256:raise ValueError("primordial OPAL source SHA256 mismatch")
        self.axes,self.grid=self.parse(raw)
        for v in (*self.axes,self.grid):v.setflags(write=False)

    @staticmethod
    def parse(raw):
        lines=raw.decode("ascii").splitlines()
        x=[];grid=[]; t=r=None
        pattern=re.compile(r"X=([\d.]+) Y=([\d.]+) Z=([\d.]+) dXc=([\d.]+) dXo=([\d.]+)")
        for i,line in enumerate(lines):
            if not line.startswith("TABLE #"):continue
            m=pattern.search(line)
            if not m:raise ValueError("unexpected OPAL composition header")
            xi,yi,zi,dc,do=map(float,m.groups())
            if zi!=0:continue
            if dc!=0 or do!=0 or abs(xi+yi-1)>1e-12:
                raise ValueError("OPAL primordial composition mismatch")
            fields=lines[i+4].split()
            if fields[0]!="logT":raise ValueError("unexpected OPAL axes")
            ri=np.asarray(fields[1:],float);ti=[];values=[]
            for row in lines[i+6:i+76]:
                f=row.split();ti.append(float(f[0]))
                val=[float(v) if v!="9.999" else math.nan for v in f[1:]]
                if len(val)>len(ri):raise ValueError("OPAL row width")
                values.append(val+[math.nan]*(len(ri)-len(val)))
            ti=np.asarray(ti)
            if t is not None and (not np.array_equal(t,ti) or not np.array_equal(r,ri)):
                raise ValueError("OPAL inconsistent axes")
            x.append(xi);t,r=ti,ri;grid.append(values)
        if not np.array_equal(x,[0,.1,.2,.35,.5,.7,.8,.9,.95,1.]) or len(t)!=70 or len(r)!=19:
            raise ValueError("OPAL primordial grid shape")
        axes=tuple(np.asarray(a,float) for a in (x,t,r))
        if any(np.any(np.diff(a)<=0) for a in axes):raise ValueError("OPAL axes not increasing")
        return axes,np.asarray(grid)


def weight(log_t,lo,hi):
    """Quintic smoothstep and first/second derivatives in input coordinate."""
    s=(log_t-lo)/(hi-lo)
    if not 0<=s<=1:raise ValueError("weight outside overlap")
    w=s**3*(10-15*s+6*s*s)
    dw=30*s*s*(1-s)**2/(hi-lo)
    ddw=60*s*(1-s)*(1-2*s)/(hi-lo)**2
    return w,dw,ddw


class PrimordialOpacityBridge:
    """Explicit log-opacity source blend; not MESA's actual interpolation."""
    def __init__(self,low_archive,high_path):
        self.low=PrimordialFerguson(low_archive);self.high=PrimordialOPAL(high_path)

    def evaluate(self,rho,t,composition):
        if not math.isfinite(t) or t<=0:raise ValueError("positive temperature")
        lt=math.log10(t)
        if lt<LOGT_LO:return self.low.evaluate(rho,t,composition)
        if lt>LOGT_HI:return self.high.evaluate(rho,t,composition)
        a=self.low.evaluate(rho,t,composition);b=self.high.evaluate(rho,t,composition)
        w,dw,_=weight(lt,LOGT_LO,LOGT_HI)
        fa,fb=math.log10(a.kappa_cgs),math.log10(b.kappa_cgs)
        return RadiativeOpacityPoint(10**((1-w)*fa+w*fb),
            (1-w)*a.dlnkappa_dlnrho+w*b.dlnkappa_dlnrho,
            (1-w)*a.dlnkappa_dlnT+w*b.dlnkappa_dlnT+dw*(fb-fa))


@dataclass(frozen=True)
class BridgeState:
    pressure_cgs:float
    internal_energy_erg_g:float
    helmholtz_erg_g:float
    entropy_erg_g_k:float
    cv_erg_g_k:float
    chi_rho:float
    chi_t:float
    gamma1:float
    gamma3_minus_one:float
    nabla_ad:float
    region:str
    overlap_max_relative:float


def _saha(r,t,radiation):
    q=evaluate_ideal_hhe(r,t,X,Y,radiation=radiation,ionization_mode="equilibrium")
    n=r/MU
    hp=q.h_fractions[1]*X*n;hep=q.he_fractions[1]*Y*n/4;hepp=q.he_fractions[2]*Y*n/4
    ne=q.electron_fraction*n
    inverse_debye=math.sqrt(4*math.pi*E2*(ne+hp+hep+4*hepp)/(K*t))
    h=4*E2*inverse_debye/(K*t)
    if math.exp(q.electron_eta)>=.01 or h>=.05:
        raise ValueError("dilute bridge Saha classical/weak guard failed")
    return q


def _single(q,region):
    return BridgeState(q.pressure_cgs,q.internal_energy_erg_g,q.helmholtz_erg_g,
        q.entropy_erg_g_k,q.cv_erg_g_k,q.chi_rho,q.chi_t,q.gamma1,q.gamma3_minus_one,
        q.nabla_ad,region,0.)


def evaluate_bridge(r,t,parts,*,radiation):
    """Explicit H=.725, He=.275, Z=0 fixed baryonic atoms-zero model.

    Admitted only within the predeclared dilute rho/T box, with existing
    independent source-specific classical/weak guards and strict overlap
    comparison. No extrapolation, fallback, or arbitrary composition.
    """
    r,t=float(r),float(t)
    if not (math.isfinite(r) and math.isfinite(t) and RHO_MIN<=r<=RHO_MAX and T_MIN<=t<=T_MAX):
        raise ValueError("primordial EOS bridge dilute box only")
    if type(radiation) is not bool:raise ValueError("explicit radiation bool")
    if not isinstance(parts,MolecularPartitions) or parts.source_sha256!=tuple(SOURCE_HASHES.items()):
        raise ValueError("explicit authenticated molecular source required")
    def molecular():
        return evaluate_molecular_hhe(r,t,X,Y,parts,radiation=radiation,
                   mass_convention="baryonic",energy_zero="neutral_atoms")
    if t<T_LO:return _single(molecular(),"molecular")
    if t>T_HI:return _single(_saha(r,t,radiation),"saha")
    a=molecular();b=_saha(r,t,radiation)
    # Both same neutral atom zero and baryonic masses. Check the narrow
    # overlap independently at each true EOS query, not only on a grid.
    scale=K*t/MU
    errors=[abs(a.pressure_cgs/b.pressure_cgs-1),abs(a.cv_erg_g_k/b.cv_erg_g_k-1),
            abs(a.gamma1/b.gamma1-1),abs(a.helmholtz_erg_g-b.helmholtz_erg_g)/max(scale,abs(a.helmholtz_erg_g),abs(b.helmholtz_erg_g)),
            abs(a.internal_energy_erg_g-b.internal_energy_erg_g)/max(scale,abs(a.internal_energy_erg_g),abs(b.internal_energy_erg_g))]
    if max(errors)>OVERLAP_TOL:raise ValueError("EOS source overlap discrepancy exceeds predeclared guard")
    w,dw,ddw=weight(min(math.log(T_HI),max(math.log(T_LO),math.log(t))),math.log(T_LO),math.log(T_HI))
    af,bf=a.helmholtz_erg_g,b.helmholtz_erg_g
    au,bu=a.internal_energy_erg_g,b.internal_energy_erg_g
    df=bf-af;du=bu-au
    f=(1-w)*af+w*bf
    u=(1-w)*au+w*bu-dw*df
    s=(u-f)/t
    p=(1-w)*a.pressure_cgs+w*b.pressure_cgs
    pt=(1-w)*a.pressure_cgs*a.chi_t+w*b.pressure_cgs*b.chi_t+dw*(b.pressure_cgs-a.pressure_cgs)
    pr=(1-w)*a.pressure_cgs*a.chi_rho+w*b.pressure_cgs*b.chi_rho
    # Since F_l = F-U with l=ln T, derivative of U includes both
    # first and second weight derivative terms.
    cv=(1-w)*a.cv_erg_g_k+w*b.cv_erg_g_k+(2*dw*du-(ddw+dw)*df)/t
    chi_t=pt/p;chi_rho=pr/p
    g3=pt/(r*t*cv);g1=chi_rho+chi_t*g3
    if not all(math.isfinite(v) for v in (p,u,f,s,cv,g1,g3)) or min(p,cv,pr,pt,g1,g3)<=0:
        raise ValueError("unstable thermodynamic bridge")
    return BridgeState(p,u,f,s,cv,chi_rho,chi_t,g1,g3,g3/g1,"blend",max(errors))
