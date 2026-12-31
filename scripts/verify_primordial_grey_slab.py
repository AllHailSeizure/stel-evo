"""Bounded fixed H/He grey LTE optically thick slab, not a star/atmosphere.

Independent native EOS table with independent source interpolation and
mass-column integration vs candidate analytic EOS and optical-depth solve.
"""
import argparse
from hashlib import sha256
import json
import math
from pathlib import Path
import tempfile

import numpy as np
from scipy.integrate import solve_ivp, trapezoid
from scipy.interpolate import RectBivariateSpline
from scipy.optimize import brentq
from stel_evo.microphysics import Composition
from stel_evo.molecular_reference import load_partitions,evaluate_molecular_hhe
from stel_evo.primordial_opacity import PrimordialFerguson, ARCHIVE_SHA256
from verify_primordial_envelope_domain import opacity_reference
from verify_molecular_reference import compile_probe,native,NATA_HASHES

X=.725;Y=.275;G=5.;TEFF=2600.;TAU0=10.;TAU1=20.
# Manufactured independently fixed pressure boundary, not tuned to source.
P0=3000.
RHO_MIN=1e-9;RHO_MAX=2e-7
T_MIN=4350.;T_MAX=5200.


def temperature(tau):
    return TEFF*(.75*(tau+2/3))**.25


def rho_invert(pressure,t,eval_p):
    if not T_MIN<t<T_MAX or not pressure>0:raise ValueError("slab EOS query outside mesh")
    r=math.exp(brentq(lambda log_r:eval_p(math.exp(log_r),t)/pressure-1,
                      math.log(RHO_MIN),math.log(RHO_MAX),xtol=2e-13))
    if not RHO_MIN<r<RHO_MAX:raise ValueError("slab state outside mesh")
    return r


def sample(tau,p,z,eval_p,eval_k):
    t=temperature(tau)
    rho=np.array([rho_invert(float(pp),float(tt),eval_p) for pp,tt in zip(p,t)])
    kap=np.array([eval_k(float(rr),float(tt)) for rr,tt in zip(rho,t)])
    # Independent thickness-space integrations of mass/hydrostatic and
    # optical depth, not the integrated equation's coordinates.
    col=(float(p[-1])-P0)/G
    tau_check=float(trapezoid(kap*rho,z))
    column_check=float(trapezoid(rho,z))
    # F/F_target = (d T^4/dz)/(3/4*T_eff^4*kappa*rho).
    dtdz=np.gradient(t**4,z,edge_order=2)
    flux=dtdz/(.75*TEFF**4*kap*rho)
    return dict(tau=tau.tolist(),pressure=p.tolist(),temperature=t.tolist(),density=rho.tolist(),kappa=kap.tolist(),
        thickness=z.tolist(),column_mass=col,total_thickness=float(z[-1]),
        tau_integral_relative=tau_check/(TAU1-TAU0)-1,
        hydrostatic_integral_relative=column_check/col-1,
        max_interior_flux_relative=float(max(abs(flux[2:-2]-1))))


def candidate_run(eos,opacity,n,rtol):
    def ode(tau,state):
        p,z=state; t=temperature(tau);r=rho_invert(p,t,eos);k=opacity(r,t)
        return G/k,1/(r*k)
    sol=solve_ivp(ode,(TAU0,TAU1),[P0,0.],method="DOP853",rtol=rtol,
                  atol=[P0*rtol*1e-3,1e3],max_step=(TAU1-TAU0)/n,dense_output=True)
    if not sol.success:raise ValueError("candidate slab integration failed")
    tau=np.linspace(TAU0,TAU1,4*n+1)
    p,z=sol.sol(tau)
    return sample(tau,p,z,eos,opacity)


def native_run(eos,opacity,n,rtol):
    # Independently integrate optical depth as a function of mass column.
    # Pressure follows exactly from hydrostatic balance, not as ODE state.
    def ode(m,state):
        tau,z=state;t=temperature(tau);p=P0+G*m
        r=rho_invert(p,t,eos);k=opacity(r,t)
        return k,1/r
    def event(m,state):return state[0]-TAU1
    event.terminal=True;event.direction=1
    sol=solve_ivp(ode,(0,10000.),[TAU0,0.],method="Radau",rtol=rtol,
        atol=[rtol*1e-2,1e3],max_step=10000/n,dense_output=True,events=event)
    if not sol.success or len(sol.t_events[0])!=1:raise ValueError("native slab integration failed")
    m_end=float(sol.t_events[0][0])
    tau=np.linspace(TAU0,TAU1,4*n+1)
    m=np.array([0.]+[brentq(lambda v:float(sol.sol(v)[0])-tt,0,m_end,xtol=1e-10)
                   for tt in tau[1:-1]]+[m_end])
    p=P0+G*m;z=sol.sol(m)[1]
    return sample(tau,p,z,eos,opacity)


def compare(a,b):
    return dict(column_mass=a["column_mass"]/b["column_mass"]-1,
                thickness=a["total_thickness"]/b["total_thickness"]-1,
                pressure=a["pressure"][-1]/b["pressure"][-1]-1,
                density=a["density"][-1]/b["density"][-1]-1)


def execute(archive,partitions,source,compiler,args,cc):
    parts=load_partitions(partitions);op=PrimordialFerguson(archive)
    def candidate_p(r,t):
        return evaluate_molecular_hhe(r,t,X,Y,parts,radiation=True,
            energy_zero="neutral_molecules",mass_convention="neutral_atomic_reference").pressure_cgs
    def candidate_k(r,t):return op.evaluate(r,t,Composition(X,Y,0.)).kappa_cgs
    independent=opacity_reference(archive,0.)
    def native_k(r,t):
        lt=math.log10(t);lr=math.log10(r)-3*lt+18
        return 10**float(independent([X,lt,lr])[0])
    result=dict(scope="manufactured grey LTE plane-parallel tau 10..20; no stellar, atmospheric or M3 gate claim",
        X=X,Y=Y,Z=0.,g_cgs=G,Teff=TEFF,pressure_boundary=P0,tau=[TAU0,TAU1],
        opacity_sha256=ARCHIVE_SHA256,partition_hashes=dict(parts.source_sha256),native_hashes=NATA_HASHES,
        candidate=[],native=[])
    with tempfile.TemporaryDirectory(prefix="nata-grey-") as tmp:
        work=Path(tmp);compile_probe(source,work,compiler,args,cc)
        for grid,n in ((12,24),(24,48),(48,96)):
            rr=np.linspace(np.log(RHO_MIN),np.log(RHO_MAX),grid)
            tt=np.linspace(np.log(T_MIN),np.log(T_MAX),grid)
            pairs=[(math.exp(r),math.exp(t),X,Y) for r in rr for t in tt]
            p=np.asarray([v["pressure"] for v in native(work,pairs)]).reshape(grid,grid)
            if np.any(p<=0) or np.any(np.diff(p,axis=0)<=0):raise ValueError("native pressure grid nonmonotone")
            interp=RectBivariateSpline(rr,tt,np.log(p),kx=3,ky=3,s=0.)
            def native_p(r,t):
                lr,lt=math.log(r),math.log(t)
                if not rr[0]-1e-13<=lr<=rr[-1]+1e-13 or not tt[0]<=lt<=tt[-1]:
                    raise ValueError("native table extrapolation")
                return math.exp(float(interp(lr,lt)[0,0]))
            # Withheld genuine native states, independent of table training.
            probes=[(math.exp((rr[i]+rr[i+1])/2),math.exp((tt[j]+tt[j+1])/2),X,Y)
                    for i,j in [(0,0),(grid//2,grid//2),(grid-2,grid-2),(grid//3,grid-3)]]
            exact=native(work,probes)
            err=max(abs(native_p(r,t)/v["pressure"]-1) for (r,t,_,_),v in zip(probes,exact))
            if err>2e-4:raise ValueError("native pressure interpolation unresolved")
            a=candidate_run(candidate_p,candidate_k,n,1e-9)
            b=native_run(native_p,native_k,n,1e-9)
            b["native_interpolation_holdout_max"]=err;b["native_grid"]=grid
            result["candidate"].append(a);result["native"].append(b)
            print("grid",grid,"candidate",a["column_mass"],a["total_thickness"],
                "native",b["column_mass"],b["total_thickness"],"holdout",err,flush=True)
    for rows in (result["candidate"],result["native"]):
        for a in rows:
            if (abs(a["tau_integral_relative"])>2e-3 or abs(a["hydrostatic_integral_relative"])>2e-3
                or a["max_interior_flux_relative"]>2e-2):
                raise ValueError("independent spatial conservation/flux unresolved")
    result["candidate_refinement"]=compare(result["candidate"][-1],result["candidate"][-2])
    result["native_refinement"]=compare(result["native"][-1],result["native"][-2])
    if max(abs(v) for k in ("candidate_refinement","native_refinement") for v in result[k].values())>1e-3:
        raise ValueError("slab refinement unresolved")
    result["cross_source_fine"]=compare(result["candidate"][-1],result["native"][-1])
    return result


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("archive",type=Path);p.add_argument("partitions",type=Path);p.add_argument("source",type=Path)
    p.add_argument("--compiler",default="gfortran");p.add_argument("--compiler-arg",action="append",default=[])
    p.add_argument("--cc",default="gcc");p.add_argument("--output",required=True,type=Path);a=p.parse_args()
    a.output.write_text(json.dumps(execute(a.archive,a.partitions,a.source,a.compiler,a.compiler_arg,a.cc),indent=2,allow_nan=False)+"\n")
