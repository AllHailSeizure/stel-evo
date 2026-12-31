"""Independent exact Z0 OPAL opacity and dilute Helmholtz bridge checks."""
import argparse
from dataclasses import asdict
from hashlib import sha256
import json
import math
from pathlib import Path
import re

import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.optimize import brentq

from stel_evo.microphysics import Composition
from stel_evo.molecular_reference import load_partitions
from stel_evo.primordial_bridge import (
    PrimordialOPAL,PrimordialOpacityBridge,OPAL_SHA256,
    evaluate_bridge,X,Y,RHO_MIN,RHO_MAX,T_LO,T_HI,T_MIN,T_MAX,
    LOGT_LO,LOGT_HI,
)
from verify_primordial_envelope_domain import opacity_reference


def independent_opal(path):
    raw=Path(path).read_bytes()
    if sha256(raw).hexdigest()!=OPAL_SHA256:raise ValueError("wrong pinned OPAL source")
    lines=raw.decode("ascii").splitlines()
    x=[];grid=[];t=r=None
    # Independently enumerate source tables by header labels and exact
    # numeric string fields; skip all nonzero metal or enhancement tables.
    for i,line in enumerate(lines):
        if not line.startswith("TABLE #"):continue
        vals=re.findall(r"(?:X|Y|Z|dXc|dXo)=([\d.]+)",line)
        if len(vals)!=5:raise ValueError("unexpected table header")
        xi,yi,zi,dc,do=map(float,vals)
        if zi!=0:continue
        if dc or do or abs(xi+yi-1)>1e-12:raise ValueError("not primordial")
        ri=np.fromstring(lines[i+4][4:],sep=" ")
        rows=[]
        for l in lines[i+6:i+76]:
            # Source regular whitespace-separated data, independently locate
            # decimal strings and fill only absent entries with NaN.
            v=[float(z) for z in re.findall(r"[-+]?\d+\.\d+",l)]
            if not v or len(v)>20:raise ValueError("unexpected OPAL row")
            v.extend([math.nan]*(20-len(v)));rows.append(v)
        a=np.asarray(rows);ti=a[:,0]
        if t is not None and (not np.array_equal(t,ti) or not np.array_equal(r,ri)):
            raise ValueError("source axes differ")
        t,r=ti,ri;x.append(xi);grid.append(np.where(a[:,1:]==9.999,math.nan,a[:,1:]))
    return RegularGridInterpolator((x,t,r),np.asarray(grid),bounds_error=True)


def independent_opacity_blend(low,high,x,r,t):
    lt=math.log10(t);lr=math.log10(r)-3*lt+18
    if lt<LOGT_LO:return 10**float(low([x,lt,lr])[0])
    if lt>LOGT_HI:
        q=float(high([x,lt,lr])[0])
        if not math.isfinite(q):raise ValueError("invalid independent source opacity")
        return 10**q
    a=float(low([x,lt,lr])[0]);b=float(high([x,lt,lr])[0])
    if not math.isfinite(a+b):raise ValueError("invalid independent overlap")
    s=(lt-LOGT_LO)/(LOGT_HI-LOGT_LO)
    # Independent polynomial representation (complement).
    w=1-(1-s)**3*(1+3*s+6*s*s)
    return 10**((1-w)*a+w*b)


def verify_opacity(low_path,high_path):
    model=PrimordialOpacityBridge(low_path,high_path)
    low=opacity_reference(low_path,0.); high=independent_opal(high_path)
    g=model.high.grid
    if not np.array_equal(g,high.values,equal_nan=True):raise ValueError("independent source parse disagrees")
    # Every source cell corner physically usable; missing-cell rejects
    # remain distinct from raw finite node inventory.
    accepted=0;rejected=0;err=[]
    for i in range(len(model.high.axes[0])-1):
        for j in range(len(model.high.axes[1])-1):
            for k in range(len(model.high.axes[2])-1):
                x,lt,lr=[float((a[b]+a[b+1])/2) for a,b in zip(model.high.axes,(i,j,k))]
                r=10**(lr+3*lt-18);t=10**lt
                actual=float(high([x,lt,lr])[0])
                try:q=model.high.evaluate(r,t,Composition(x,1-x,0.))
                except ValueError:
                    if math.isfinite(actual):raise
                    rejected+=1;continue
                if not math.isfinite(actual):raise ValueError("unsupported high source admitted")
                accepted+=1;err.append(abs(math.log10(q.kappa_cgs)-actual))
    overlap=[];rejected_overlap=0;deriv=[]
    for x in np.linspace(.1,.9,17):
        for lt in np.linspace(LOGT_LO,LOGT_HI,17):
            for lr in np.linspace(-8.,1.,37):
                t=10**lt;r=10**(lr+3*lt-18)
                try:
                    a=model.low.evaluate(r,t,Composition(x,1-x,0.))
                    b=model.high.evaluate(r,t,Composition(x,1-x,0.))
                except ValueError:
                    rejected_overlap+=1;continue
                q=model.evaluate(r,t,Composition(x,1-x,0.))
                # Clamp roundoff of independently reconstructed logR axis.
                rr=min(1.,max(-8.,math.log10(r)-3*lt+18))
                aa=float(low([x,lt,rr])[0]);bb=float(high([x,lt,rr])[0])
                s=(lt-LOGT_LO)/(LOGT_HI-LOGT_LO)
                w=1-(1-s)**3*(1+3*s+6*s*s)
                overlap.append(dict(delta_log=float(math.log10(b.kappa_cgs/a.kappa_cgs)),
                  error=abs(math.log10(q.kappa_cgs)-((1-w)*aa+w*bb))))
    rng=np.random.default_rng(8302);h=1e-6
    for _ in range(300):
        # Random interior points avoid nondifferentiable tabular grid lines.
        x=float(rng.uniform(.1,.9));lt=float(rng.uniform(LOGT_LO+.001,LOGT_HI-.001));lr=float(rng.uniform(-7.9,.9))
        r,t=10**(lr+3*lt-18),10**lt;c=Composition(x,1-x,0.)
        q=model.evaluate(r,t,c)
        dr=(math.log(independent_opacity_blend(low,high,x,r*math.exp(h),t))-
            math.log(independent_opacity_blend(low,high,x,r*math.exp(-h),t)))/(2*h)
        dt=(math.log(independent_opacity_blend(low,high,x,r,t*math.exp(h)))-
            math.log(independent_opacity_blend(low,high,x,r,t*math.exp(-h))))/(2*h)
        deriv.append(max(abs(dr-q.dlnkappa_dlnrho),abs(dt-q.dlnkappa_dlnT)))
    if max(err)>1e-10 or max(v["error"] for v in overlap)>1e-10 or max(deriv)>1e-5:
        raise ValueError("independent opacity interpolation/derivative mismatch")
    return dict(raw_finite_nodes=int(np.isfinite(g).sum()),raw_missing_nodes=int(np.isnan(g).sum()),
        valid_cells=accepted,rejected_cells=rejected,max_midpoint_log10_error=max(err),
        overlap_points=len(overlap),rejected_overlap=rejected_overlap,
        overlap_source_log10_min_median_max=[float(v) for v in np.quantile([q["delta_log"] for q in overlap],[0,.5,1])],
        max_overlap_log10_error=max(v["error"] for v in overlap),max_derivative_error=max(deriv))


def thermo_derivative(r,t,parts,radiation=True):
    def ev(rr,tt):return evaluate_bridge(rr,tt,parts,radiation=radiation)
    a=ev(r,t);h=1e-4
    rp,rm=ev(r*math.exp(h),t),ev(r*math.exp(-h),t)
    tp,tm=ev(r,t*math.exp(h)),ev(r,t*math.exp(-h))
    pd=r*(rp.helmholtz_erg_g-rm.helmholtz_erg_g)/(2*h)
    sd=-(tp.helmholtz_erg_g-tm.helmholtz_erg_g)/(2*h*t)
    cv=(tp.internal_energy_erg_g-tm.internal_energy_erg_g)/(2*h*t)
    maxwell=(rp.internal_energy_erg_g-rm.internal_energy_erg_g)/(2*h)-a.pressure_cgs/r*(1-a.chi_t)
    def adiabatic(rr):
        root=math.exp(brentq(lambda v:ev(rr,math.exp(v)).entropy_erg_g_k/a.entropy_erg_g_k-1,
                            math.log(t)-4*h,math.log(t)+4*h,xtol=1e-13))
        return ev(rr,root).pressure_cgs
    gamma=(math.log(adiabatic(r*math.exp(h)))-math.log(adiabatic(r*math.exp(-h))))/(2*h)
    err=dict(pressure=abs(pd/a.pressure_cgs-1),entropy=abs(sd/a.entropy_erg_g_k-1),
             cv=abs(cv/a.cv_erg_g_k-1),maxwell=abs(maxwell)/(a.pressure_cgs/r),gamma1=abs(gamma/a.gamma1-1))
    if max(err.values())>2e-5:raise ValueError(f"bridge thermodynamic identity failed {r,t,radiation}: {err}")
    return err


def verify_eos(parts):
    # Exact rectangular overlap guards and full two-sided derivative tests.
    overlap=[]
    for r in np.geomspace(RHO_MIN,RHO_MAX,9):
        for t in np.geomspace(T_LO,T_HI,17):
            # Endpoint exp/log representation normalized to exact limits.
            q=evaluate_bridge(min(RHO_MAX,max(RHO_MIN,float(r))),
                min(T_HI,max(T_LO,float(t))),parts,radiation=True)
            overlap.append(q.overlap_max_relative)
    derivative=[]
    for r in (2e-10,1e-9,5e-9):
        for t in (4400,T_LO,T_LO*.99995,T_LO*1.00005,7000,T_HI,T_HI*.99995,T_HI*1.00005,9000,15000,20000):
            derivative.append(thermo_derivative(r,t,parts,True))
    for r,t in ((1e-9,T_LO),(1e-9,7000),(1e-9,T_HI),(1e-9,15000)):
        derivative.append(thermo_derivative(r,t,parts,False))
    # Strict denser/diluter/outside T examples, never fall back.
    rejected=[]
    for r,t in ((1.01e-8,7000),(1e-7,7000),(.99e-10,7000),(1e-9,4299),(1e-9,20501),(1e-8,12000)):
        try:evaluate_bridge(r,t,parts,radiation=True)
        except ValueError as exc:
            if (r,t)==(1e-8,12000) and "weak guard" not in str(exc):
                raise ValueError("broad-grid weak guard negative control did not exercise actual guard") from exc
            rejected.append(dict(rho=r,t=t,reason=str(exc)))
        else:raise ValueError("inadmissible EOS was accepted")
    return dict(overlap_points=len(overlap),max_overlap_relative=max(overlap),
        derivative_points=len(derivative),derivative_max={k:max(v[k] for v in derivative) for k in derivative[0]},
        rejected=rejected)


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("low",type=Path);p.add_argument("high",type=Path)
    p.add_argument("partitions",type=Path);p.add_argument("--output",required=True,type=Path);a=p.parse_args()
    parts=load_partitions(a.partitions)
    result=dict(scope="primordial Z0 narrow EOS/opacity overlap diagnostic, not a star",
        opacity=verify_opacity(a.low,a.high),eos=verify_eos(parts))
    a.output.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
