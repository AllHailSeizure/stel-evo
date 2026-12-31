"""Bounded original FreeEOS local stencils, not an executed MESA/global table."""
from __future__ import annotations
import argparse
from collections import defaultdict
from hashlib import sha256
import json
import math
from pathlib import Path
import re
import subprocess
import numpy as np
from scipy.interpolate import CubicSpline, make_interp_spline
from verify_mesa_builder_constraints import (
    ARCHIVE_SHA256, ARCHIVED, SOURCES, CGAS, MESA_COMMIT, authenticate, builder_mix,
    conditional_moments, evaluate, source_policy, verify_sources,
)

GRID_SOURCES = {
    "eos/eosFreeEOS_builder/rn_all":"111701eb52dde840e4082bfda2aba15f862735c9dd85babbbd66d239219cc7ac",
    "eos/private/eosdt_support.f90":"f7914f18df279054bfe89dbf1e704f645cda0f3d5ef62bc4e0e3d9c2874cd4aa",
    "eos/private/eosdt_load_tables.f90":"e371d86185a52baef36b8160aa9c796990ddee99abf26fe6d7ee147ed1c9df0b",
}
# Exact version-51 grid and source-defined not-a-knot boundary setting.
# Only local padded subsets; actual full-table spline derivatives unknown.
Q0,DQ,NQ=-10.09,.03,527
T0,DT,NT=2.1,.02,306
PADS=(2,4,6)
CRAD=math.pi**2*(1.380649e-16)**4/(60*(6.62607015e-27/(2*math.pi))**3*(2.99792458e10)**2)*4/2.99792458e10
FIELDS=("log_gas_pressure","log_energy","log_entropy","mu")


def composition_axes(mesa):
    p=authenticate(mesa/"eos/eosFreeEOS_builder/rn_all",GRID_SOURCES["eos/eosFreeEOS_builder/rn_all"])
    pairs=re.findall(r"^\./free_eos_table\s+([\d.]+)\s+([\d.]+)\s+mesa-FreeEOS_\w+\.data",p.read_text(),re.M)
    out=defaultdict(list)
    for z,x in pairs:out[float(z)].append(float(x))
    if len(out)!=15 or any(len(set(xs))!=len(xs) or sorted(xs)!=xs for xs in out.values()):
        raise ValueError("unexpected original composition axes")
    return {z:np.array(xs) for z,xs in sorted(out.items())}


def x_weights(axis,x):
    """Source-defined X interpolation restricted to the pilot interior."""
    if not math.isfinite(x) or not axis[1]<x<=axis[-3]:
        raise ValueError("outside predeclared interior X interpolation")
    j=int(np.searchsorted(axis,x,side="left"))
    nodes=axis[j-2:j+2]
    if len(nodes)!=4 or not np.allclose(np.diff(nodes),.1,atol=2e-15,rtol=0):
        raise ValueError("unequal X stencil not supported in pilot")
    c=(x-nodes[1])/.1
    if not 0<=c<=1+1e-14:raise ValueError("X interpolation outside interval")
    c=min(1.,c)
    weights=np.array([-c*(c-1)**2/2,(2-c*c*(5-3*c))/2,
                      c*(1+c*(4-3*c))/2,c*c*(c-1)/2])
    # Independent direct Lagrange products on both quadratic stencils.
    def quad(a):
        return np.array([math.prod((x-y)/(v-y) for j,y in enumerate(a) if i!=j)
                         for i,v in enumerate(a)])
    reference=np.r_[(1-c)*quad(nodes[:3]),0.]+np.r_[0.,c*quad(nodes[1:])]
    if np.max(abs(weights-reference))>3e-15:raise ValueError("X weight implementation mismatch")
    return nodes,weights


def composition_weights(axes,x,z):
    zs=np.array(list(axes))
    if not math.isfinite(z) or not zs[0]<z<zs[-1]:raise ValueError("outside original Z axis")
    j=int(np.searchsorted(zs,z,side="right")); lo,hi=zs[j-1:j+1]
    b=(z-lo)/(hi-lo)
    if hi>.04:raise ValueError("outside predeclared low-Z source domain")
    out=[]
    for zn,bn in ((lo,1-b),(hi,b)):
        xs,ws=x_weights(axes[zn],x)
        out.extend(((float(zn),float(xn)),float(bn*a)) for xn,a in zip(xs,ws))
    if abs(sum(a for _,a in out)-1)>3e-15:raise ValueError("composition weight sum")
    return out


def local_indices(v,start,step,n,padding):
    if not math.isfinite(v) or padding not in PADS:raise ValueError("invalid local grid request")
    j=math.floor((v-start)/step); idx=tuple(range(j-padding,j+2+padding))
    if idx[0]<0 or idx[-1]>=n:raise ValueError("local spline would cross global grid boundary")
    return idx


def grid_state(i,j):
    if not 0<=i<NQ or not 0<=j<NT:raise ValueError("outside original grid")
    q=Q0+i*DQ; t=T0+j*DT
    return 10**(q+2*t-12),10**t


def source_batch(driver,eps,nodes):
    driver=Path(driver).resolve(strict=True)
    lines=[]
    for idx,(rho,temp) in enumerate(nodes,1):
        lines.append(f"{idx} 1 {rho:.17g} {temp:.17g} "+" ".join(f"{v:.17g}" for v in eps))
    p=subprocess.run([str(driver)],input="\n".join(lines)+"\n",text=True,capture_output=True,timeout=90)
    d=np.asarray([[float(v) for v in line.split()[1:]] for line in p.stdout.splitlines() if line.startswith("RESULT ")])
    if (p.returncode or d.shape!=(len(nodes),22) or not np.isfinite(d).all()
            or not np.array_equal(d[:,0],np.arange(1,len(nodes)+1)) or (d[:,1]<0).any()):
        raise ValueError("invalid original FreeEOS batch output")
    vals=[]
    for (rho,temp),a in zip(nodes,d):
        pressure=math.exp(a[2]); pg=pressure-CRAD*temp**4/3
        # Original builder invokes fallback on a bad result or negative grad_ad.
        # Reconstruct required logs/denominators and three consistency metrics.
        if min(pg,a[8],a[11],a[17],a[18],a[19],a[21],a[10])<=0 or abs(math.exp(a[5])/rho-1)>1e-8:
            raise ValueError("source node requires rejection; no MESA fallback")
        derived=(rho/pressure*a[9]+a[4]-1,temp*a[13]/a[10]-1,
                 -rho*temp*a[12]/(pressure*a[4])-1,math.log(a[19]))
        if not np.isfinite(derived).all():raise ValueError("invalid builder derived values")
        vals.append([math.log(pg),math.log(a[8]),math.log(a[11]),1/a[18]])
    return np.asarray(vals)


def local_spline(q,t,qi,ti,values):
    qs=Q0+np.array(qi)*DQ;ts=T0+np.array(ti)*DT
    if not (qs[0]<q<qs[-1] and ts[0]<t<ts[-1]) or not np.isfinite(values).all():
        raise ValueError("out of local spline domain")
    a=make_interp_spline(qs,values,axis=0)
    b=make_interp_spline(ts,a(q),axis=0)
    y=b(t); dq=make_interp_spline(ts,a(q,nu=1),axis=0)(t);dt=b(t,nu=1)
    # Independent algorithm (piecewise polynomials), reversed axis order.
    c=CubicSpline(ts,values,axis=1)
    e=CubicSpline(qs,c(t),axis=0)
    ref=e(q);refq=e(q,1);reft=CubicSpline(qs,c(t,1),axis=0)(q)
    diffs=[float(np.max(np.abs(a-b)/np.maximum(1,np.abs(b)))) for a,b in ((y,ref),(dq,refq),(dt,reft))]
    if max(diffs)>1e-9:raise ValueError("independent local spline disagreement")
    # Independent centered difference in original local coordinates.
    h=1e-5
    fdq=(CubicSpline(qs,c(t),axis=0)(q+h)-CubicSpline(qs,c(t),axis=0)(q-h))/(2*h)
    fdt=(CubicSpline(qs,c(t+h),axis=0)(q)-CubicSpline(qs,c(t-h),axis=0)(q))/(2*h)
    fd=max(float(np.max(abs(dq-fdq)/np.maximum(1,abs(dq)))),float(np.max(abs(dt-fdt)/np.maximum(1,abs(dt)))))
    if fd>1e-7:raise ValueError("finite difference local spline disagreement")
    return y,dq,dt,diffs,fd


def thermodynamic_residuals(values,derivs,rho,temp):
    """Diagnostic only: interpolated functions, not native stored derivative columns."""
    p,e,s,mu=map(float,values);s*=CGAS
    _,chi_t,eld,elt,sld,slt=map(float,derivs)
    if min(p,e,s,mu,elt,slt)<=0:raise ValueError("nonpositive local thermodynamic state")
    return dict(maxwell_energy=abs(rho*e*eld/p-(1-chi_t)),
                entropy_cv_relative=abs(temp*s*slt/(e*elt)-1),
                maxwell_entropy=abs(-rho*temp*s*sld/p-chi_t))


def verify(mesa:Path,archived:Path,archive:Path,driver:Path):
    driver=driver.resolve(strict=True)
    verify_sources(mesa,archived);authenticate(archive,ARCHIVE_SHA256)
    for p,h in GRID_SOURCES.items():authenticate(mesa/p,h)
    f,w=builder_mix(mesa);axes=composition_axes(mesa)
    data=np.genfromtxt(archived/"LOGS_to_end_core_h_burn/history.data",names=True,skip_header=5)
    if len(data)!=31:raise ValueError("unexpected archive rows")
    rows=[];req=defaultdict(set);cases=[]
    for index,row in enumerate(data):
        m=conditional_moments(*(float(row[k]) for k in ("center_h1","center_he4","center_c12","center_o16","center_ye","center_abar")))
        eok,ook,q=source_policy(row,m)
        if not(eok and ook):continue
        t=float(row["log_center_T"]);rho=10**float(row["log_center_Rho"]);T=10**t
        case=composition_weights(axes,m["xh"],m["z"])
        qi=local_indices(q,Q0,DQ,NQ,max(PADS));ti=local_indices(t,T0,DT,NT,max(PADS))
        for k,_ in case:req[k].update((i,j) for i in qi for j in ti)
        rows.append(dict(row=index,q=q,t=t,rho=rho,temp=T,x=m["xh"],z=m["z"],
                         actual=dict(pressure=10**float(row["log_center_P"]),entropy=float(row["center_entropy"]),mu=float(row["center_mu"]))))
        cases.append(case)
    if [r["row"] for r in rows]!=list(range(23)):raise ValueError("frozen source-domain selection changed")
    cache={};repeat=[]
    for (z,x),nodes in sorted(req.items()):
        eps=np.r_[x,1-x-z,z*f]/w;nodes=sorted(nodes);states=[grid_state(i,j) for i,j in nodes]
        values=source_batch(driver,eps,states)
        # Deterministic first, middle, last nodes, in reverse order and isolated.
        for i in reversed((0,len(nodes)//2,len(nodes)-1)):
            one=source_batch(driver,eps,[states[i]])[0]
            repeat.append(float(np.max(abs(one-values[i])/np.maximum(1,abs(one)))))
        for (i,j),val in zip(nodes,values):cache[(z,x,i,j)]=val
    if max(repeat)>1e-9:raise ValueError("original source batch order dependence")
    result=[]
    for r,case in zip(rows,cases):
        vals=[];derivs=[];independent=[];fd_checks=[];q=r["q"];t=r["t"]
        for p in PADS:
            qi=local_indices(q,Q0,DQ,NQ,p);ti=local_indices(t,T0,DT,NT,p)
            v=np.zeros(4);dq=np.zeros(4);dt=np.zeros(4)
            for (z,x),a in case:
                y,d,e,err,fd=local_spline(q,t,qi,ti,np.asarray([[cache[(z,x,i,j)] for j in ti] for i in qi]));v+=a*y;dq+=a*d;dt+=a*e;independent.extend(err);fd_checks.append(fd)
            pg=math.exp(v[0]);pr=CRAD*r["temp"]**4/3
            vals.append([pg+pr,math.exp(v[1]),math.exp(v[2])/CGAS,v[3]])
            # Exact source chain rule d/d ln rho, T for the local approximation.
            dlnd=dq/math.log(10);dlnT=(dt-2*dq)/math.log(10)
            derivs.append([((pg*dlnd[0])/(pg+pr)),((pg*dlnT[0]+4*pr)/(pg+pr)),float(dlnd[1]),float(dlnT[1]),float(dlnd[2]),float(dlnT[2])])
        direct=evaluate(driver,r["rho"],r["temp"],np.r_[r["x"],1-r["x"]-r["z"],r["z"]*f]/w)
        base=dict(pressure=direct["pressure"],entropy=direct["entropy"]/CGAS,mu=direct["mu"])
        mapping={"pressure":0,"entropy":2,"mu":3}
        result.append(dict(**r,values_by_padding=np.asarray(vals).tolist(),local_derivatives_by_padding=derivs,
                           archived_relative={k:float(vals[-1][i]/r["actual"][k]-1) for k,i in mapping.items()},
                           direct_relative={k:base[k]/r["actual"][k]-1 for k in mapping},
                           padding_relative=np.max(abs(np.asarray(vals[1:])/vals[:-1]-1),axis=1).tolist(),
                           independent_max=max(independent),finite_difference_max=max(fd_checks),
                           thermodynamic_residuals=thermodynamic_residuals(vals[-1],derivs[-1],r["rho"],r["temp"])))
    return dict(scope="local original FreeEOS source stencils only, not global MESA tables or a stellar track",mesa_commit=MESA_COMMIT,
                source_hashes={**SOURCES,**GRID_SOURCES},archive_hashes=ARCHIVED,freeeos_archive_sha256=ARCHIVE_SHA256,
                driver_sha256=sha256(driver.read_bytes()).hexdigest(),pads=PADS,
                source_nodes=len(cache),composition_count=len(req),independent_native_repeats=len(repeat),native_repeat_max=max(repeat),
                rows=result,excluded_rows=list(range(23,31)))


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    for p in ("mesa","archived","archive","driver","output"):ap.add_argument("--"+p,type=Path,required=True)
    a=ap.parse_args();report=verify(a.mesa,a.archived,a.archive,a.driver);a.output.write_text(json.dumps(report,indent=2,sort_keys=True,allow_nan=False)+"\n")
