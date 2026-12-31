"""Ideal dilute H/He/H2 local LTE benchmark, not a stellar/evolution EOS.

Caller-owned authenticated Barklem & Collet (2016/2022) partition tables.
No pressure ionization, electron degeneracy, nonideal interactions, metals,
molecular ions or remaining molecules. The numerical box is not a proof of
physical completeness. Both energy-zero and mass convention are explicit.
"""
from dataclasses import dataclass
from hashlib import sha256
import math
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
from scipy.special import logsumexp

from .microphysics import K_B_CGS as K, M_U_CGS as MU, A_RAD_CGS
from .ionization_reference import H_CGS as H, M_E_CGS as ME, EV_ERG as EV
from .ionization_reference import H_ION_EV, HE1_ION_EV, HE2_ION_EV

SOURCE_COMMIT="cd2f54ed46687659017b343763e95478ed93653e"
SOURCE_HASHES={
    "table1.dat":"08387a4d0ae4bf0fc0ee6cee8e8e1ad9d47ca434ebe85f85da57d2d5ad0848dd",
    "table6.dat":"2fa8cf81dc27d0492cbf27ec482bd5187212a42beb3259bef5d8e8bce0f5281f",
    "table8_vNov2022.dat":"64f355c9447247417a068358ee0b4390ef86e05b0b1372238204b6f2d3e134b5",
}
SPECIES=("H","H2","H+","H-","He","He+","He++","e-")
ATOMIC=("H_I","H_II","H-","He_I","He_II","He_III")
# H nuclei, He nuclei, charge; fixed independent nuclear inventories.
A=np.array([[1,2,1,1,0,0,0,0],[0,0,0,0,1,1,1,0],
            [0,0,1,-1,0,1,2,-1]],dtype=float)
H_AFFINITY_EV=.754195  # NIST Chemistry WebBook, H anion
A0=5.29177210903e-9
E2=2.307077552e-19
M_H_NEUTRAL=1.6735575e-24  # source comparison convention
M_HE_NEUTRAL=4.002602*MU


def _table(raw,names):
    lines=raw.decode("ascii").splitlines()
    t=np.asarray([float(z) for z in lines[2].split()[2:]])
    if len(t)!=42 or np.any(np.diff(t)<=0):
        raise ValueError("partition temperature axis mismatch")
    rows={}
    for line in lines[3:]:
        v=line.split()
        if v and v[0] in names:
            if v[0] in rows:
                raise ValueError("duplicate source species")
            rows[v[0]]=np.asarray([float(q) for q in v[1:]])
    if set(rows)!=set(names) or any(q.shape!=t.shape or not np.isfinite(q).all() or np.any(q<=0)
                                  for q in rows.values()):
        raise ValueError("partition source rows invalid")
    return t,rows


@dataclass(frozen=True)
class MolecularPartitions:
    """Only construct with load_partitions from pinned caller-owned sources."""
    dissociation_ev:float
    curves:tuple
    source_sha256:tuple


def load_partitions(directory):
    raw={}
    for key,expected in SOURCE_HASHES.items():
        data=(Path(directory)/key).read_bytes()
        if sha256(data).hexdigest()!=expected:
            raise ValueError("partition source SHA256 mismatch: "+key)
        raw[key]=data
    row=[v.split() for v in raw["table1.dat"].decode("ascii").splitlines() if v.split() and v.split()[0]=="H2"]
    if len(row)!=1 or float(row[0][-2])!=4.478007:
        raise ValueError("source H2 adopted D0 mismatch")
    tm,mol=_table(raw["table6.dat"],("H2",))
    ta,atom=_table(raw["table8_vNov2022.dat"],ATOMIC)
    if not np.array_equal(tm,ta):
        raise ValueError("partition source axes differ")
    q=[atom["H_I"],mol["H2"],atom["H_II"],atom["H-"],
       atom["He_I"],atom["He_II"],atom["He_III"],np.full_like(tm,2.)]
    # C2 interpolation for Cv; keep surrounding nodes on both sides.
    use=tm>=1000
    curves=tuple(CubicSpline(np.log(tm[use]),np.log(v[use]),extrapolate=False) for v in q)
    return MolecularPartitions(float(row[0][-2]),curves,tuple(SOURCE_HASHES.items()))


@dataclass(frozen=True)
class MolecularState:
    species_number_cm3:tuple
    h2_nuclear_fraction:float
    free_electron_per_baryon:float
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
    charge_residual:float
    nuclei_residual:float
    electron_fugacity:float
    max_heavy_fugacity:float
    neutral_packing:float
    weak_coupling_exponent:float
    molecular_zero_offset_erg_g:float


def evaluate_molecular_hhe(rho,t,x,y,partitions,*,radiation,mass_convention,energy_zero):
    """Research-only fixed X,Y H/He/H2 equilibrium; exact stored source needed.

    Masses of ion stages equal their corresponding neutral/nuclear mass, with
    electron translation explicit; binding mass differences are neglected.
    No molecular ions; no metal chemistry. No implicit extension of domain.
    """
    rho,t,x,y=map(float,(rho,t,x,y))
    if (not all(math.isfinite(v) for v in (rho,t,x,y)) or not 1e-10<=rho<=1e-6
            or not 2000<=t<=8000 or not .1<=x<=.9 or not .1<=y<=.9 or abs(x+y-1)>1e-12):
        raise ValueError("dilute H/He research box: rho=1e-10..1e-6, T=2000..8000, mixed X+Y=1")
    if type(radiation) is not bool or mass_convention not in ("baryonic","neutral_atomic_reference") or energy_zero not in ("neutral_atoms","neutral_molecules"):
        raise ValueError("explicit radiation, mass and energy convention required")
    if not isinstance(partitions,MolecularPartitions) or partitions.source_sha256!=tuple(SOURCE_HASHES.items()):
        raise ValueError("authenticated partition source required")
    mh,mhe=(MU,4*MU) if mass_convention=="baryonic" else (M_H_NEUTRAL,M_HE_NEUTRAL)
    m=np.array([mh,2*mh,mh,mh,mhe,mhe,mhe,ME])
    kt=K*t
    lt=math.log(t)
    q=np.array([float(c(lt)) for c in partitions.curves])
    qp=np.array([float(c(lt,1)) for c in partitions.curves])
    qpp=np.array([float(c(lt,2)) for c in partitions.curves])
    if not np.isfinite([q,qp,qpp]).all():
        raise ValueError("nonfinite partition moments")
    e=EV*np.array([0.,-partitions.dissociation_ev,H_ION_EV,-H_AFFINITY_EV,
                    0.,HE1_ION_EV,HE1_ION_EV+HE2_ION_EV,0.])
    ln_lambda3=3*np.log(H/np.sqrt(2*math.pi*m*kt))
    # n_i=exp(log_z_i + A_i lambda), where A includes conservation.
    log_z=q-ln_lambda3-e/kt
    nh=rho*x/mh; nhe=rho*y/mhe
    # n_H^2/n_H2 and ionization/detachment constants in number-density units.
    diss=math.exp(2*log_z[0]-log_z[1])
    sh=math.exp(log_z[2]+log_z[7]-log_z[0])
    detach=math.exp(log_z[0]+log_z[7]-log_z[3])
    she1=log_z[5]+log_z[7]-log_z[4]
    she2=log_z[6]+log_z[7]-log_z[5]

    def number(logne):
        ne=math.exp(logne); a=1+sh/ne+ne/detach
        h=2*nh/(a+math.sqrt(a*a+8*nh/diss))
        he=np.array([0.,she1-logne,she1+she2-2*logne])
        he=nhe*np.exp(he-logsumexp(he))
        return np.array([h,h*h/diss,h*sh/ne,h*ne/detach,*he,ne])

    def residual(v):
        n=number(v)
        pos=n[2]+n[5]+2*n[6]; neg=n[3]+n[7]
        return (pos-neg)/max(pos,neg)
    lo,hi=math.log(nh+nhe)-160,math.log(nh+2*nhe)+2
    if not residual(lo)>0>residual(hi):
        raise ValueError("electron neutrality not bracketed")
    n=number(brentq(residual,lo,hi,xtol=2e-13,rtol=1e-14))
    charge=abs(residual(math.log(n[-1])))
    nuclei=max(abs((A@n)[:2]/np.array([nh,nhe])-1))
    if charge>1e-10 or nuclei>1e-12 or not np.isfinite(n).all():
        raise ValueError("species conservation failed")
    fugacity=np.exp(np.log(n)+ln_lambda3-q)
    packing=(n[0]+n[1]+n[3]+n[4])*A0**3
    # Debye diagnostic with the actually ionized species, not nuclear Z.
    # Include max occupied positive pair (He++/He++ is trace at these T).
    kappa=math.sqrt(4*math.pi*E2/kt*float((A[2]**2)@n))
    weak=4*E2*kappa/kt
    if max(fugacity)>=.01 or packing>=1e-3 or weak>=.05:
        raise ValueError("dilute/classical weak-interaction guard failed")

    pr=A_RAD_CGS*t**4/3 if radiation else 0.
    eps=kt*(1.5+qp)+e
    f=(n@(kt*(np.log(n)+ln_lambda3-q-1)+e)-pr)/rho
    u=(n@eps+3*pr)/rho
    gauge=nh*partitions.dissociation_ev*EV/(2*rho)
    if energy_zero=="neutral_molecules":
        f+=gauge;u+=gauge
    s=(u-f)/t
    p=kt*float(n.sum())+pr
    # Analytic constrained equilibrium derivative of log number densities.
    # Normalize rows to handle tiny free-charge populations.
    mat=(A*n)@A.T
    scale=np.sqrt(np.diag(mat))
    normal=mat/np.outer(scale,scale)

    def deriv(l,b):
        lam=np.linalg.solve(normal,(b-A@(n*l))/scale)/scale
        return n*(l+A.T@lam)
    nt=deriv(1.5+qp+e/kt,np.zeros(3))
    nr=deriv(np.zeros(8),np.array([nh,nhe,0.]))
    pt=kt*(float(n.sum())+float(nt.sum()))+4*pr
    p_r=kt*float(nr.sum())
    cv=(float(nt@eps+n@(kt*(1.5+qp+qpp)))+12*pr)/(rho*t)
    ct=pt/p;cr=p_r/p
    g3=pt/(rho*t*cv);g1=cr+ct*g3
    if min(cv,g1,g3,p_r,pt)<=0 or not all(math.isfinite(v) for v in (p,u,f,s,cv,g1,g3)):
        raise ValueError("unstable molecular thermodynamics")
    return MolecularState(tuple(float(v) for v in n),float(2*n[1]/nh),float(n[-1]*MU/rho),
        float(p),float(u),float(f),float(s),float(cv),float(cr),float(ct),float(g1),float(g3),
        float(g3/g1),float(charge),float(nuclei),float(fugacity[-1]),float(max(fugacity[:-1])),
        float(packing),float(weak),float(gauge))
