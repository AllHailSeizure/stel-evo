"""External FreeEOS 2.2.1 EOS1 diagnostic; no GPL source or binary distributed."""
import argparse
from collections import defaultdict
import hashlib
import json
import math
from pathlib import Path
import subprocess

import numpy as np

from stel_evo.opal_eos_reference import OpalEosReference,SOURCE_SHA256,metal_mass_shares

ARCHIVE_SHA256="a0c323a8a735c899db5e71f0286ce82ba262cc56382f5eb0dbe8432dc5b041e9"
MASSES=np.array([1.0079,4.0026,12.011,14.0067,15.9994,20.179])
# FreeEOS 2.2.1 constants.h uses CODATA 2002.
A_RAD=8*math.pi**5*(8.314472e7/6.0221415e23)**4/(15*6.6260693e-27**3*2.99792458e10**3)


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def source_eps(x):
    """Same elemental mass fractions and weights as OPAL's gmass."""
    mf=np.array([x,1-x-.02,*[.02*metal_mass_shares()[e] for e in ("C","N","O","Ne")]])
    return np.r_[mf/MASSES,np.zeros(14)]


def evaluate(driver,rho,t,eps,mode=11):
    """Fresh process per state; EOS1 full ionization detail, fixed rho,T."""
    line=f"1 {mode} {rho:.17g} {t:.17g} "+" ".join(f"{e:.17g}" for e in eps)+"\n"
    proc=subprocess.run([str(driver)],input=line,text=True,capture_output=True,timeout=10)
    lines=[l for l in proc.stdout.splitlines() if l.startswith("RESULT ")]
    if proc.returncode or len(lines)!=1:
        raise ValueError("FreeEOS did not return exactly one result: "+
                         proc.stdout[-150:]+proc.stderr[-150:])
    d=np.array([float(v) for v in lines[0].split()[1:]])
    if d.shape!=(18,) or not np.all(np.isfinite(d)) or d[0]!=1 or d[1]<0:
        raise ValueError("invalid FreeEOS result or failed convergence")
    p=math.exp(d[2])
    cv=d[10]/t
    if p<=0 or cv<=0 or d[3]<=0 or d[14]<=0:
        raise ValueError("nonphysical FreeEOS result")
    return dict(iterations=int(d[1]),pressure=p,chi_rho=d[3],chi_t=d[4],
                rho=math.exp(d[5]),rho_dlogrho=d[6],rho_dlogt=d[7],
                energy=d[8],energy_dlogrho=d[9],cv=cv,
                entropy=d[11],entropy_dlogrho=d[12],entropy_dlogt=d[13],
                gamma1=d[14],nabla_ad=d[17])


def identity(q,rho,t):
    return dict(Maxwell_abs=abs(rho*q["energy_dlogrho"]/q["pressure"]-(1-q["chi_t"])),
                Gamma1_abs=abs(q["gamma1"]-q["chi_rho"]-
                               q["chi_t"]**2*q["pressure"]/(rho*t*q["cv"])),
                entropyCv_rel=abs(q["entropy_dlogt"]/q["cv"]-1),
                density_rel=abs(q["rho"]/rho-1),
                density_derivative_abs=max(abs(q["rho_dlogrho"]-1),abs(q["rho_dlogt"])))


def radiation_control(gas,total,rho,t):
    p=A_RAD*t**4/3
    u=A_RAD*t**4/rho
    cv=4*A_RAD*t**3/rho
    s=4*A_RAD*t**3/(3*rho)
    # Normalize to total state scale, not tiny photon contributions subject
    # to catastrophic subtractive cancellation.
    return dict(P_scaled=abs(total["pressure"]-gas["pressure"]-p)/total["pressure"],
                u_scaled=abs(total["energy"]-gas["energy"]-u)/max(abs(total["energy"]),p/rho),
                Cv_scaled=abs(total["cv"]-gas["cv"]-cv)/total["cv"],
                s_scaled=abs(total["entropy"]-gas["entropy"]-s)/max(abs(total["entropy"]),total["cv"]))


def fd_control(driver,rho,t,eps,q,h):
    rp,rm=[evaluate(driver,rho*math.exp(d*h),t,eps) for d in (1,-1)]
    tp,tm=[evaluate(driver,rho,t*math.exp(d*h),eps) for d in (1,-1)]
    return dict(Maxwell_abs=abs((rp["energy"]-rm["energy"])/(2*h)*rho/q["pressure"]-(1-q["chi_t"])),
                Cv_rel=abs((tp["energy"]-tm["energy"])/(2*h*t*q["cv"])-1),
                entropy_rel=abs((tp["entropy"]-tm["entropy"])/(2*h*q["cv"])-1),
                chi_rho_abs=abs(math.log(rp["pressure"]/rm["pressure"])/(2*h)-q["chi_rho"]),
                chi_t_abs=abs(math.log(tp["pressure"]/tm["pressure"])/(2*h)-q["chi_t"]))


def same_side_cv_errors(t,h,mm,m,p,pp):
    """One-sided secants in physical T at each side's sampled Cv."""
    below=t*math.exp(-2*h)*math.expm1(h)
    above=t*math.exp(h)*math.expm1(h)
    return ((m["energy"]-mm["energy"])/(below*m["cv"])-1,
            (pp["energy"]-p["energy"])/(above*p["cv"])-1)


def summary(rows):
    return {k:np.quantile([r[k] for r in rows],[.5,.95,.99,1.]).tolist() for k in rows[0]} if rows else {}


def audit(opal,archive,driver):
    if digest(archive)!=ARCHIVE_SHA256:
        raise ValueError("unexpected FreeEOS source archive SHA256")
    by_x=defaultdict(list)
    for b in OpalEosReference(opal).blocks():
        by_x[b[0].composition.x].append(b)
    rows=[]
    fails=[]
    fd_rows=[]
    rad_rows=[]
    controls=[]
    for x,blocks in by_x.items():
        eps=source_eps(x)
        seen=set()
        case_idx=0
        for rr in (1e-8,1e-6,1e-4,1e-2,1.,10.,100.):
            b=min(blocks,key=lambda b:abs(math.log10(b[0].density_cgs/rr)))
            for tt in (5000.,10000.,13000.,32500.,1e5,1e6,2.5e6,5e6,1.5e7,4e7):
                n=min(b,key=lambda n:abs(math.log10(n.temperature_k/tt)))
                if abs(math.log10(n.temperature_k/tt))>.05 or n.temperature_k>4e7:
                    continue
                rho,t=n.density_cgs,n.temperature_k
                if (rho,t) in seen:
                    continue
                seen.add((rho,t))
                case=[x,rho,t]
                case_idx+=1
                try:
                    g=evaluate(driver,rho,t,eps)
                except (ValueError,subprocess.TimeoutExpired) as exc:
                    fails.append(["gas",case,str(exc)]);continue
                err=dict(P_rel=abs(g["pressure"]/n.pressure_cgs-1),Cv_rel=abs(g["cv"]/n.cv_erg_g_k-1),
                         Gamma1_abs=abs(g["gamma1"]-n.gamma1),nabla_ad_abs=abs(g["nabla_ad"]-n.nabla_ad))
                rows.append(dict(case=case,gas=g,source_cv=n.cv_erg_g_k,errors=err,identity=identity(g,rho,t)))
                try:
                    total=evaluate(driver,rho,t,eps,mode=1)
                    rad_rows.append(dict(case=case,errors=radiation_control(g,total,rho,t)))
                except (ValueError,subprocess.TimeoutExpired) as exc:
                    fails.append(["radiation",case,str(exc)])
                if case_idx%5==1:
                    for h in (1e-4,1e-5):
                        try:
                            fd_rows.append(dict(case=case,h=h,errors=fd_control(driver,rho,t,eps,g,h)))
                        except (ValueError,subprocess.TimeoutExpired) as exc:
                            fails.append(["finite difference",case,h,str(exc)])
    # The three specific problematic shared-anchor spline states are
    # independent negative controls, not part of the aggregate grid.
    for rho,t in ((1.778279e-7,32500.),(1.7782791e-6,13000.),(1.778279e-5,13000.)):
        b=min(by_x[0.],key=lambda b:abs(b[0].density_cgs/rho-1))
        n=min(b,key=lambda n:abs(n.temperature_k/t-1))
        if n.density_cgs!=rho or n.temperature_k!=t:
            raise ValueError("missing exact source control")
        try:
            g=evaluate(driver,rho,t,source_eps(0.))
            controls.append(dict(case=[0.,rho,t],source_cv=n.cv_erg_g_k,gas=g,
                                 Cv_relative=abs(g["cv"]/n.cv_erg_g_k-1)))
        except (ValueError,subprocess.TimeoutExpired) as exc:
            fails.append(["spline negative control",[0.,rho,t],str(exc)])
    # Frozen molecular switch control at the worst 1 MK finite difference
    # from exploratory source probes. Distinguish a small jump from a
    # derivative error within either side.
    switch=[]
    rho,t,x=.0099999998,1e6,.8
    eps=source_eps(x)
    q=evaluate(driver,rho,t,eps)
    for h in (1e-3,1e-4,1e-5,1e-6,1e-7,1e-8):
        mm,m,p,pp=[evaluate(driver,rho,t*math.exp(d*h),eps) for d in (-2,-1,1,2)]
        lower_cv_rel,upper_cv_rel=same_side_cv_errors(t,h,mm,m,p,pp)
        switch.append(dict(h=h,central_cv_rel=(p["energy"]-m["energy"])/(2*h*t*q["cv"])-1,
                           lower_cv_rel=lower_cv_rel,upper_cv_rel=upper_cv_rel,
                           energy_difference=p["energy"]-m["energy"],
                           energy_jump_estimate=p["energy"]-m["energy"]-2*h*t*q["cv"],
                           pressure_difference=p["pressure"]-m["pressure"],
                           pressure_jump_estimate=p["pressure"]-m["pressure"]-2*h*q["pressure"]*q["chi_t"]))
    bands={"all":rows,"hot":[r for r in rows if r["case"][2]>=2.5e6],
           "cool":[r for r in rows if r["case"][2]<1e5]}
    return dict(archive_sha256=ARCHIVE_SHA256,driver_sha256=digest(driver),opal_sha256=SOURCE_SHA256,
                rows=rows,failures=fails,controls=controls,molecular_switch=dict(case=[x,rho,t],base=q,refinement=switch),fd_rows=fd_rows,radiation_rows=rad_rows,quantile_levels=[.5,.95,.99,1.],
                source_errors={k:dict(count=len(v),metrics=summary([r["errors"] for r in v])) for k,v in bands.items()},
                analytic_identity=summary([r["identity"] for r in rows]),
                radiation_count=len(rad_rows),radiation_errors=summary([r["errors"] for r in rad_rows]),
                fd_errors={str(h):dict(count=sum(r["h"]==h for r in fd_rows),
                                       metrics=summary([r["errors"] for r in fd_rows if r["h"]==h]))
                           for h in (1e-4,1e-5)},validated_evolving_eos=False)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("opal")
    p.add_argument("archive")
    p.add_argument("driver",type=lambda v:Path(v).resolve())
    a=p.parse_args()
    print(json.dumps(audit(a.opal,a.archive,a.driver),indent=2))
