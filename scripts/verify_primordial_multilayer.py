"""Manufactured primordial multi-layer grey hydrostatic segment.

Independent optical depth versus mass-column solves; exact matched elemental
number densities in native NATA via explicit mass and energy-gauge transforms.
No whole-star, atmospheric spectral or evolving-network claim.
"""
import argparse
import json
import math
from pathlib import Path
import tempfile

import numpy as np
from scipy.integrate import solve_ivp,trapezoid
from scipy.interpolate import RectBivariateSpline
from scipy.optimize import brentq

from stel_evo.microphysics import Composition,M_U_CGS as MU
from stel_evo.molecular_reference import load_partitions,M_H_NEUTRAL,M_HE_NEUTRAL,EV
from stel_evo.primordial_bridge import (
    evaluate_bridge,PrimordialOpacityBridge,X,Y,RHO_MIN,RHO_MAX,
    T_MIN,T_MAX,T_LO,T_HI,OPAL_SHA256,
)
from stel_evo.primordial_opacity import ARCHIVE_SHA256
from verify_primordial_envelope_domain import opacity_reference
from verify_primordial_bridge import independent_opal,independent_opacity_blend
from verify_molecular_reference import compile_probe,native,NATA_HASHES

G=.1;P0=1000.;TEFF=2600.;TAU0=10.;T_END=20000.
TAU1=4/3*(T_END/TEFF)**4-2/3
# Full nominal EOS rectangle fails the predeclared weak-coupling guard
# near 12000 K at rho=1e-8. This pressure grid is deliberately narrower.
PRESSURE_RHO_MAX=6e-9
SCALE=X*M_H_NEUTRAL/MU+Y*M_HE_NEUTRAL/(4*MU)
XN=(X*M_H_NEUTRAL/MU)/SCALE
YN=1-XN
# NATA source H2 D0=4.478073 eV; reference fully molecular H2 zero.
NATA_MOLECULAR_GAUGE_PER_BARYONIC_GRAM=X*4.478073*EV/(2*MU)


def temperature(tau):return TEFF*(.75*(tau+2/3))**.25


def mapped_native(work,states):
    """Actual native with identical H/He counts per physical volume.

    Source density/atomic mass fractions transformed to baryonic number
    convention; U/S multiplied by source/baryonic density scale, and U
    offset to the isolated neutral atomic zero. Pressure unchanged.
    """
    result=[]
    for start in range(0,len(states),128):
        batch=states[start:start+128]
        values=native(work,[(r*SCALE,t,XN,YN) for r,t in batch])
        for q,(_,t) in zip(values,batch):
            r=dict(q)
            r["energy"]=q["energy"]*SCALE-NATA_MOLECULAR_GAUGE_PER_BARYONIC_GRAM
            r["entropy"]=q["entropy"]*SCALE
            r["helmholtz"]=r["energy"]-t*r["entropy"]
            result.append(r)
    return result


def native_thermo_checks(work,parts):
    states=[(r,t) for r in (2e-10,2e-9,8e-9) for t in (4400.,T_LO,7000.,T_HI,9000.,15000.,20000.)]
    h=1e-4;req=[]
    for r,t in states:
        req.extend([(r,t),(r,t*math.exp(h)),(r,t*math.exp(-h)),(r*math.exp(h),t),(r*math.exp(-h),t)])
    actual=mapped_native(work,req);rows=[]
    for i,(r,t) in enumerate(states):
        n,tp,tm,rp,rm=actual[5*i:5*i+5]
        cv=(tp["energy"]-tm["energy"])/(2*h*t)
        ct=(math.log(tp["pressure"])-math.log(tm["pressure"]))/(2*h)
        cr=(math.log(rp["pressure"])-math.log(rm["pressure"]))/(2*h)
        if cv<=0:raise ValueError("native local source Cv nonpositive")
        gamma=cr+ct*ct*n["pressure"]/(r*t*cv)
        a=evaluate_bridge(r,t,parts,radiation=True)
        rows.append(dict(rho=r,t=t,region=a.region,
            candidate_pressure=a.pressure_cgs,native_pressure=n["pressure"],
            pressure_relative=a.pressure_cgs/n["pressure"]-1,
            energy_relative=(a.internal_energy_erg_g-n["energy"])/max(abs(n["energy"]),abs(a.internal_energy_erg_g)),
            helmholtz_relative=(a.helmholtz_erg_g-n["helmholtz"])/max(abs(n["helmholtz"]),abs(a.helmholtz_erg_g)),
            cv_relative=a.cv_erg_g_k/cv-1,gamma1_relative=a.gamma1/gamma-1))
    return rows


def axes(n):
    rr=np.linspace(math.log(RHO_MIN),math.log(PRESSURE_RHO_MAX),n)
    segments=[np.linspace(math.log(a),math.log(b),n) for a,b in
              ((T_MIN,T_LO),(T_LO,T_HI),(T_HI,T_MAX))]
    tt=np.concatenate((segments[0],segments[1][1:],segments[2][1:]))
    return rr,tt


def build_pressure_table(rr,tt,direct):
    states=[(min(PRESSURE_RHO_MAX,max(RHO_MIN,math.exp(r))),min(T_MAX,max(T_MIN,math.exp(t))))
            for r in rr for t in tt]
    p=np.asarray(direct(states)).reshape(len(rr),len(tt))
    if np.any(p<=0) or np.any(np.diff(p,axis=0)<=0) or not np.isfinite(p).all():
        raise ValueError("nonmonotone pressure table")
    spline=RectBivariateSpline(rr,tt,np.log(p),kx=3,ky=3,s=0.)
    def f(r,t):
        lr,lt=math.log(r),math.log(t)
        if not rr[0]<=lr<=rr[-1] or not tt[0]<=lt<=tt[-1]:
            raise ValueError("pressure table extrapolation forbidden")
        return math.exp(float(spline(lr,lt)[0,0]))
    probes=[(math.exp((rr[i]+rr[i+1])/2),math.exp((tt[j]+tt[j+1])/2))
            for i,j in [(0,0),(len(rr)//2,len(tt)//3),
                        (len(rr)-2,2*len(tt)//3),(len(rr)//3,len(tt)-2),
                        (len(rr)//2,len(tt)//2),(len(rr)-2,len(tt)-2)]]
    exact=direct(probes)
    error=max(abs(f(r,t)/q-1) for (r,t),q in zip(probes,exact))
    if error>5e-3:raise ValueError("independent pressure interpolation unresolved")
    return f,error


def density(P,t,pressure):
    if not T_MIN<=t<=T_MAX or P<=0:raise ValueError("outside reduced slab state")
    # exact bounded log endpoints, no hidden extrapolation.
    lo,hi=math.log(RHO_MIN),math.log(PRESSURE_RHO_MAX)
    r=math.exp(brentq(lambda z:pressure(min(PRESSURE_RHO_MAX,max(RHO_MIN,math.exp(z))),t)/P-1,
                      lo+1e-12,hi-1e-12,xtol=2e-13))
    if not RHO_MIN<r<PRESSURE_RHO_MAX:raise ValueError("outside reduced slab density")
    return r


def sample(tau,p,z,pressure,opacity):
    t=temperature(tau)
    r=np.asarray([density(float(a),float(b),pressure) for a,b in zip(p,t)])
    k=np.asarray([opacity(float(a),float(b)) for a,b in zip(r,t)])
    col=(float(p[-1])-P0)/G
    flux=np.gradient(t**4,z,edge_order=2)/(.75*TEFF**4*k*r)
    layers={region:int(np.count_nonzero(mask)) for region,mask in
            (("molecular",t<T_LO),("blend",(t>=T_LO)&(t<=T_HI)),("saha",t>T_HI))}
    if min(layers.values())<2:raise ValueError("did not sample each layer")
    return dict(tau=tau.tolist(),temperature=t.tolist(),pressure=p.tolist(),density=r.tolist(),kappa=k.tolist(),
        thickness=z.tolist(),column_mass=col,total_thickness=float(z[-1]),layer_samples=layers,
        tau_integral_relative=float(trapezoid(k*r,z))/(TAU1-TAU0)-1,
        hydrostatic_integral_relative=float(trapezoid(r,z))/col-1,
        max_interior_flux_relative=float(max(abs(flux[2:-2]-1))))


def solve_candidate(pressure,opacity,n):
    def ode(logtau,state):
        tau=math.exp(logtau);t=temperature(tau);p,z=state
        r=density(p,t,pressure);k=opacity(r,t)
        return G*tau/k,tau/(r*k)
    a,b=math.log(TAU0),math.log(TAU1)
    sol=solve_ivp(ode,(a,b),[P0,0.],method="DOP853",rtol=1e-9,atol=[1e-7,1e4],
             max_step=(b-a)/n,dense_output=True)
    if not sol.success:raise ValueError("candidate integration failed")
    ls=np.linspace(a,b,16*n+1);p,z=sol.sol(ls)
    return sample(np.exp(ls),p,z,pressure,opacity)


def solve_native(pressure,opacity,n):
    def ode(m,state):
        tau,z=state;t=temperature(tau);p=P0+G*m
        r=density(p,t,pressure);k=opacity(r,t)
        return k,1/r
    def event(m,state):return state[0]-TAU1
    event.terminal=True;event.direction=1
    sol=solve_ivp(ode,(0,30000.),[TAU0,0.],method="Radau",rtol=1e-9,atol=[1e-7,1e4],
             max_step=30000/n,dense_output=True,events=event)
    if not sol.success or len(sol.t_events[0])!=1:raise ValueError("native independent integration failed")
    mend=float(sol.t_events[0][0])
    tau=np.geomspace(TAU0,TAU1,16*n+1)
    m=np.asarray([0.]+[brentq(lambda q:float(sol.sol(q)[0])-v,0,mend,xtol=1e-10)
                      for v in tau[1:-1]]+[mend])
    return sample(tau,P0+G*m,sol.sol(m)[1],pressure,opacity)


def compare(a,b):
    return dict(column=a["column_mass"]/b["column_mass"]-1,
        thickness=a["total_thickness"]/b["total_thickness"]-1,
        pressure=a["pressure"][-1]/b["pressure"][-1]-1,
        density=a["density"][-1]/b["density"][-1]-1)


def execute(low,high,partitions,source,compiler,args,cc):
    parts=load_partitions(partitions)
    op=PrimordialOpacityBridge(low,high);comp=Composition(X,Y,0.)
    independent_low=opacity_reference(low,0.);independent_high=independent_opal(high)
    ca=lambda r,t:op.evaluate(r,t,comp).kappa_cgs
    nb=lambda r,t:independent_opacity_blend(independent_low,independent_high,X,r,t)
    cache={}
    def cand(states):
        vals=[]
        for r,t in states:
            k=(r,t)
            if k not in cache:cache[k]=evaluate_bridge(r,t,parts,radiation=True).pressure_cgs
            vals.append(cache[k])
        return vals
    report=dict(scope="reduced primordial fixed H/He grey plane-parallel hydrostatic segment; not whole atmosphere or evolution",
      X=X,Y=Y,Z=0.,g_cgs=G,pressure_start=P0,Teff=TEFF,tau=[TAU0,TAU1],temperature_end=T_END,pressure_table_density_bounds=[RHO_MIN,PRESSURE_RHO_MAX],
      native_density_scale=SCALE,native_mass_fractions=[XN,YN],
      native_molecular_to_atomic_gauge_erg_baryonic_g=NATA_MOLECULAR_GAUGE_PER_BARYONIC_GRAM,
      low_source_sha256=ARCHIVE_SHA256,high_source_sha256=OPAL_SHA256,native_source_hashes=NATA_HASHES,
      partition_source_hashes=dict(parts.source_sha256),candidate=[],native=[])
    with tempfile.TemporaryDirectory(prefix="nata-multilayer-") as tmp:
        work=Path(tmp);compile_probe(source,work,compiler,args,cc)
        report["actual_native_thermo"]=native_thermo_checks(work,parts)
        def native_press(states):return [v["pressure"] for v in mapped_native(work,states)]
        for n,steps in ((9,32),(17,64),(33,128)):
            rr,tt=axes(n)
            p,ep=build_pressure_table(rr,tt,cand)
            print("candidate table",n,len(tt),"holdout",ep,flush=True)
            q,eq=build_pressure_table(rr,tt,native_press)
            print("native table",n,len(tt),"holdout",eq,flush=True)
            a=solve_candidate(p,ca,steps);b=solve_native(q,nb,steps)
            a["pressure_holdout_max"]=ep;b["pressure_holdout_max"]=eq
            a["pressure_grid"]=[n,len(tt)];b["pressure_grid"]=[n,len(tt)]
            report["candidate"].append(a);report["native"].append(b)
            print(n,"columns",a["column_mass"],b["column_mass"],"thickness",a["total_thickness"],b["total_thickness"],flush=True)
    for series in (report["candidate"],report["native"]):
        for a in series:
            if (abs(a["tau_integral_relative"])>2e-2 or abs(a["hydrostatic_integral_relative"])>2e-2
                    or a["max_interior_flux_relative"]>3e-2):
                raise ValueError("independent spatial optical/hydrostatic/flux control unresolved")
    report["candidate_refinement"]=compare(report["candidate"][-1],report["candidate"][-2])
    report["native_refinement"]=compare(report["native"][-1],report["native"][-2])
    report["cross_source_fine"]=compare(report["candidate"][-1],report["native"][-1])
    if max(abs(v) for k in ("candidate_refinement","native_refinement") for v in report[k].values())>2e-3:
        raise ValueError("reduced multilayer refinement unresolved")
    return report


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("low",type=Path);p.add_argument("high",type=Path)
    p.add_argument("partitions",type=Path);p.add_argument("source",type=Path)
    p.add_argument("--compiler",default="gfortran");p.add_argument("--compiler-arg",action="append",default=[])
    p.add_argument("--cc",default="gcc");p.add_argument("--output",required=True,type=Path);a=p.parse_args()
    a.output.write_text(json.dumps(execute(a.low,a.high,a.partitions,a.source,a.compiler,a.compiler_arg,a.cc),indent=2,allow_nan=False)+"\n")
