"""Research-only pressure-confined, uniformly mixed reduced pp-I track.

No production evolution, full network, real star, or MESA acceptance claim.
"""
import argparse
import json
import math
import os
from pathlib import Path
import select
import subprocess
import tempfile
from dataclasses import dataclass

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.special import roots_legendre
from stel_evo.coulomb_reference import evaluate_hot_coulomb
from stel_evo.hydrogen import Abundances, REACTIONS, coefficients, Q_MEV, NU_MEV, MEV_PER_MOL
from stel_evo.microphysics import G_CGS
from verify_hot_coulomb_sphere import Table, solve_temp, solve_native, solve_candidate, match
from verify_pc_eos_reference import (
    authenticate, compile_drivers, exact_density, SOURCE_SHA256, K, MU, NEAU,
)
from verify_physical_rate_sources import GRAPH, NUCLIDES


RHO_MAX=198.
X0=.7
RC0=140.
TC0=15e6
RB0=60.
DURATION=2e12
# NIST ASD ionization energies (eV): H I, He I, He II. Comparative
# convention only: the frozen neutral-atomic Q remains unchanged.
IONIZATION_OFFSET_EV=4*13.598434599702-24.587389011-54.4177655282
PP=REACTIONS.index("pp")
PEP=REACTIONS.index("pep")


def composition(x):
    if not math.isfinite(x) or not .65<=x<=.75:
        raise ValueError("outside declared reduced uniform H/He composition")
    return Abundances.from_mass_fractions({"p":x,"he4":1-x})


def native_inventory(x):
    composition(x)
    return {(1,1):x,(2,4):(1-x)/4}


class Native:
    """Persistent unmodified author code with same wrapper, explicit input inversion."""
    def __init__(self,exe):
        self.exe=exe
        self.proc=None

    def __enter__(self):
        self.proc=subprocess.Popen([str(self.exe)],stdin=subprocess.PIPE,stdout=subprocess.PIPE,
            text=True,bufsize=1,env={**os.environ,"GFORTRAN_UNBUFFERED_ALL":"1"})
        return self

    def __exit__(self,*exc):
        self.proc.stdin.close()
        try:self.proc.wait(timeout=15)
        except subprocess.TimeoutExpired:
            self.proc.kill()
            self.proc.wait()
            raise
        finally:self.proc.stdout.close()
        if self.proc.returncode!=0:raise RuntimeError("native EOS process failed")

    def raw(self,r,t,x):
        y=native_inventory(x); ni=math.fsum(y.values())
        self.proc.stdin.write(f"2 {r:.17g} {t:.17g}\n"+" ".join(
            f"{v/ni:.17g} {z} {a}" for (z,a),v in y.items())+"\n")
        self.proc.stdin.flush()
        if not select.select([self.proc.stdout],[],[],10)[0]:
            raise RuntimeError("native EOS response timeout")
        out=self.proc.stdout.readline()
        a=np.asarray([float(v) for v in out.split()])
        if len(a)!=15 or not np.isfinite(a).all() or a[-1]!=0:
            raise ValueError("invalid native EOS response")
        rad,dens,zbar,abar,z2,gam,eta,tpt,p,u,s,cv,chir,chit,phase=a
        ne=dens*NEAU; ni=ne/zbar; rho=ni*abar*MU; scale=K*ni*t
        if min(rho,p,u,s,cv,chir,chit)<=0:raise ValueError("unstable native EOS")
        return dict(actual_rho=rho,pressure=p*scale,energy=u*scale/rho,
            entropy=s*scale/(rho*t),gamma1=chir+chit**2*p/cv)

    def __call__(self,r,t,x):
        bounds(r,t)
        # The author fit redefines DENS after its first conversion, so
        # use the independently checked bracketed exact-density inversion.
        rr=brentq(lambda v:self.raw(v,t,x)["actual_rho"]/r-1,r*.98,r*1.02,
            xtol=1e-12,rtol=1e-13)
        q=self.raw(rr,t,x)
        if abs(q["actual_rho"]/r-1)>1e-10:raise ValueError("native density inversion")
        return q


def bounds(r,t):
    if not (math.isfinite(r) and math.isfinite(t) and 1<=r<=200 and 5e6<=t<=4e7):
        raise ValueError("outside retained bare-rate density/temperature domain")


def candidate(r,t,x):
    bounds(r,t)
    q=evaluate_hot_coulomb(r,t,composition(x),radiation=False)
    return dict(pressure=q.pressure_cgs,energy=q.internal_energy_erg_g,
                entropy=q.entropy_erg_g_k,gamma1=q.gamma1)


def native_rate(name,t):
    t9=t*1e-9
    f=(1.,1/t9,t9**(-1/3),t9**(1/3),t9,t9**(5/3),math.log(t9))
    return math.fsum(math.exp(math.fsum(a*b for a,b in zip(row["a"],f)))
                for row in GRAPH[name]["sets"])


def rate_pair(r,t,x,mode):
    """Same frozen source, independent scalar coefficient evaluation and mass action."""
    bounds(r,t);composition(x)
    if mode not in ("candidate","native"):raise ValueError("explicit comparison mode")
    if mode=="native":p,e=native_rate("pp",t),native_rate("pep",t)
    else:
        c=coefficients(t);p,e=float(c[PP]),float(c[PEP])
    y_e=(1+x)/2
    return .5*r*x*x*p,.5*r*r*y_e*x*x*e


def net_q(mode):
    if mode not in ("candidate","native"):raise ValueError("explicit comparison mode")
    if mode=="native":
        return .5*(4*NUCLIDES["p"]["atomic_mass_excess_mev"]-NUCLIDES["he4"]["atomic_mass_excess_mev"])
    return float((2*Q_MEV[PP]+2*Q_MEV[REACTIONS.index("pd")]+Q_MEV[REACTIONS.index("he3he3")])/2)


def nuclear_rates(pair,mode):
    """Instantaneous pp-I intermediates, two initiating events per net helium."""
    p,e=pair;gross=net_q(mode)*(p+e)*MEV_PER_MOL
    nu=(float(NU_MEV[PP])*p+float(NU_MEV[PEP])*e)*MEV_PER_MOL
    return np.array([-2*(p+e),gross,nu,gross-nu])


@dataclass
class Model:
    mode:str
    x:float
    tb:float
    scalar:dict
    effective_energy:float
    rate:np.ndarray
    profiles:np.ndarray
    weights:np.ndarray
    spatial_rate_relative:float
    spatial_energy_relative:float
    structural_radius_relative:float


def profile(tab,sc,mode,x,n):
    """Independent mass-coordinate quadrature from a separate hydrostatic integration."""
    rc=sc["central_density"];lr=math.log(rc);pc=tab.pressure(lr)
    if mode=="native":
        hc=float(tab.hh(lr));rs=math.sqrt(hc/(4*math.pi*G_CGS*rc))
        def logr(v):
            return min(lr,max(float(tab.lrho[0]),float(tab.lr_of_h(max(0.,min(1.,v))*hc))))
        def ode(s,y):
            h,v=y;l=logr(h);rr=math.exp(l-lr)
            return -v/(s*s),s*s*rr
        def event(s,y):return y[0]
        y0=(1-1e-10/6,1e-15/3);method="Radau"
    else:
        gc=float(tab.g(lr));lo=math.log(tab.rb/rc)
        rs=math.sqrt(pc/(4*math.pi*G_CGS*rc*rc))
        def logr(v):return min(lr,max(float(tab.lrho[0]),lr+min(0.,max(lo,v))))
        def ode(s,y):
            u,v=y;l=logr(u);rr=math.exp(l-lr);p=tab.pressure(l)/pc
            return -v*rr/(s*s*float(tab.g(l))*p),s*s*rr
        def event(s,y):return y[0]-lo
        y0=(-1e-10/(6*gc),1e-15/3);method="DOP853"
    event.terminal=True;event.direction=-1
    sol=solve_ivp(ode,(1e-5,30),y0,events=event,rtol=2e-11,atol=2e-13,
                  method=method,max_step=.04,dense_output=True)
    if not sol.success or len(sol.t_events[0])!=1:raise RuntimeError(f"profile shoot failed: {mode} {sol.message}; events={len(sol.t_events[0])}")
    edge=float(sol.t_events[0][0]);v_edge=float(sol.y_events[0][0,1])
    ms=4*math.pi*rc*rs**3
    if abs(ms*v_edge/sc["mass"]-1)>1e-7:raise ValueError(f"independent profile mass mismatch {ms*v_edge/sc['mass']-1:.8g}")

    def sample(count):
        z,w=roots_legendre(count); frac=(z+1)/2;w=w/2
        data=[]
        for f in frac:
            s=brentq(lambda v:float(sol.sol(v)[1])/v_edge-f,1e-5,edge,xtol=1e-12)
            l=logr(float(sol.sol(s)[0]));r=math.exp(l);t=math.exp(float(tab.lt(l)))
            p=tab.pressure(l);u=math.exp(float(tab.lu(l)))
            pp,pep=rate_pair(r,t,x,mode)
            data.append((r,t,p,u,pp,pep,-G_CGS*ms*v_edge*f/(rs*s)))
        return np.asarray(data),w
    rows,w=sample(n);other,v=sample(n//2)
    f=w@rows[:,4:6];f2=v@other[:,4:6]
    er=max(abs(f/f2-1));u=w@rows[:,3];grav=w@rows[:,6]
    ene=max(abs(u/(sc["thermal_energy"]/sc["mass"])-1),
            abs(grav/(sc["grav_energy"]/sc["mass"])-1))
    return rows,w,nuclear_rates(f,mode),float(er),float(ene),float(rs*edge/sc["radius"]-1)


class Factory:
    def __init__(self,ev,mode,pb,target,n,quadrature):
        self.ev=ev;self.mode=mode;self.pb=pb;self.target=target;self.n=n;self.quadrature=quadrature
    def structure(self,x,tb):
        if not 7e6<tb<12e6:raise ValueError("bounded boundary temperature")
        ev=lambda r,t:self.ev(r,t,x)
        rb=brentq(lambda r:ev(r,tb)["pressure"]/self.pb-1,20.,120.,xtol=1e-10)
        tab=Table(ev,rb,tb,self.n,rho_max=RHO_MAX)
        solver=solve_native if self.mode=="native" else solve_candidate
        sc=match(tab,solver,self.target)
        sc["boundary_density"]=rb
        if abs(sc["mass"]/self.target-1)>1e-8 or abs(sc["virial_residual"])>1e-6:
            raise ValueError("structure invariants failed")
        eff=(sc["thermal_energy"]+sc["grav_energy"]+
            self.pb*(4*math.pi/3)*sc["radius"]**3)/self.target
        return tab,sc,eff
    def model(self,x,tb):
        tab,sc,e=self.structure(x,tb)
        rows,w,rate,er,ene,rr=profile(tab,sc,self.mode,x,self.quadrature)
        return Model(self.mode,x,tb,sc,e,rate,rows,w,er,ene,rr)
    def target_energy(self,x,energy,guess_tb):
        if not math.isfinite(energy) or energy<=0:raise ValueError("outside positive effective-energy control")
        # Strict physical bounds; no extrapolation or thermal default.
        memo={}
        def fun(logt):
            t=math.exp(logt);k=float(t)
            if k not in memo:memo[k]=self.structure(x,k)
            return memo[k][2]/energy-1
        lo=math.log(guess_tb*.97);hi=math.log(guess_tb*1.03)
        root=brentq(fun,lo,hi,xtol=2e-13,rtol=1e-14)
        t=math.exp(root)
        tab,sc,e=memo.get(t) or self.structure(x,t)
        rows,w,rate,er,ene,rr=profile(tab,sc,self.mode,x,self.quadrature)
        if abs(e/energy-1)>1e-10:raise ValueError("energy root did not converge")
        return Model(self.mode,x,t,sc,e,rate,rows,w,er,ene,rr)


def summary(m):
    sc=m.scalar
    return dict(hydrogen=m.x,helium=1-m.x,boundary_temperature=m.tb,
        energy_per_mass=m.effective_energy,rate=m.rate.tolist(),
        min_density=sc["boundary_density"],
        max_density=sc["central_density"],min_temperature=m.tb,max_temperature=sc["central_temperature"],
        spatial_rate_relative=m.spatial_rate_relative,spatial_energy_relative=m.spatial_energy_relative,
        structural_radius_relative=m.structural_radius_relative,**sc)


def step(factory,old,dt):
    # Candidate midpoint; native independent trapezoidal fixed point.
    if old.mode=="candidate":
        mid=factory.target_energy(old.x+dt/2*old.rate[0],old.effective_energy+dt/2*old.rate[3],old.tb)
        rate=mid.rate
        end=factory.target_energy(old.x+dt*rate[0],old.effective_energy+dt*rate[3],mid.tb)
    else:
        rate=old.rate.copy()
        end=None
        for _ in range(8):
            end=factory.target_energy(old.x+dt*rate[0],old.effective_energy+dt*rate[3],
                                      old.tb if end is None else end.tb)
            trial=(old.rate+end.rate)/2
            if max(abs(trial/rate-1))<2e-8:break
            rate=trial
        else:raise RuntimeError("native time corrector failed")
    amounts=dt*rate
    dm=old.weights
    pv=float(dm@((old.profiles[:,2]+end.profiles[:,2])/2*(1/end.profiles[:,0]-1/old.profiles[:,0])))
    du=float(dm@(end.profiles[:,3]-old.profiles[:,3]))
    de=end.effective_energy-old.effective_energy
    return end,dict(delta_h=end.x-old.x,gross=amounts[1],neutrino=amounts[2],heat=amounts[3],
        energy_delta=de,scalar_ledger_relative=(de-amounts[3])/amounts[3],
        shell_ledger_relative=(du+pv-amounts[3])/amounts[3],
        shell_work=pv,shell_thermal_change=du,
        molar_consumption_error=(end.x-old.x)-amounts[0])


def run_track(factory,tb,steps):
    initial=factory.model(X0,tb);old=initial;rows=[]
    # Full EOS composition derivative at fixed mass, boundary pressure/T.
    dx=1e-4;grad=[]
    for h in (dx,dx/2):
        plus=factory.structure(X0+h,tb)[2];minus=factory.structure(X0-h,tb)[2]
        grad.append((plus-minus)/(2*h))
    for i in range(steps):
        end,ledger=step(factory,old,DURATION/steps)
        rows.append(dict(step=i+1,ledger=ledger,state=summary(end)))
        print(factory.mode,factory.n,steps,i+1,end.x,end.tb,ledger["shell_ledger_relative"],flush=True)
        old=end
    heat=math.fsum(r["ledger"]["heat"] for r in rows)
    return dict(mode=factory.mode,nodes=factory.n,quadrature=factory.quadrature,steps=steps,
        initial=summary(initial),rows=rows,final=summary(old),initial_composition_energy_derivative=grad,
        estimated_composition_energy_change=grad[-1]*(old.x-initial.x),
        total_heat=heat,total_gross=math.fsum(r["ledger"]["gross"] for r in rows),
        total_neutrino=math.fsum(r["ledger"]["neutrino"] for r in rows),
        delta_h=old.x-initial.x,integrated_scalar_residual=(old.effective_energy-initial.effective_energy-heat)/heat,
        max_shell_residual=max(abs(r["ledger"]["shell_ledger_relative"]) for r in rows))


def verify_results(rows,quick):
    """Manufactured-control numerical checks only; no change to M3 gates."""
    for r in rows:
        if r["mode"] not in ("candidate","native") or not (r["total_heat"]>0 and r["delta_h"]<0):
            raise ValueError("invalid reduced-track result")
        if len(r["rows"])!=r["steps"]:raise ValueError("incomplete trajectory")
        states=[r["initial"]]+[v["state"] for v in r["rows"]]
        for v in states:
            bounds(v["min_density"],v["min_temperature"])
            bounds(v["max_density"],v["max_temperature"])
            if abs(v["hydrogen"]+v["helium"]-1)>1e-13:raise ValueError("baryon bookkeeping")
            if (v["spatial_rate_relative"]>1e-4 or v["spatial_energy_relative"]>1e-5
                    or abs(v["structural_radius_relative"])>1e-7):
                raise ValueError("independent spatial quadrature unresolved")
        if max(abs(q["ledger"]["scalar_ledger_relative"]) for q in r["rows"])>1e-8:
            raise ValueError("scalar energy closure")
        if r["max_shell_residual"]>5e-4:raise ValueError("independent shell first-law closure")
        if abs(r["total_gross"]-r["total_neutrino"]-r["total_heat"])/r["total_heat"]>1e-12:
            raise ValueError("gross/neutrino ledger")
        g=r["initial_composition_energy_derivative"]
        if abs(g[0]/g[1]-1)>1e-4:raise ValueError("composition derivative refinement")
        if (max(abs(q["ledger"]["molar_consumption_error"]) for q in r["rows"])>1e-13
                or abs(r["delta_h"]+2*r["total_gross"]/(net_q(r["mode"])*MEV_PER_MOL))>1e-13):
            raise ValueError("uniform mixing ledger")
    def diff(a,b):
        return {k:float(a[k]/b[k]-1) for k in ("delta_h","total_heat","total_neutrino")} | {
            k:float(a["final"][k]/b["final"][k]-1)
            for k in ("central_density","central_temperature","radius","boundary_temperature")}
    result={}
    modes=tuple(m for m in ("candidate","native") if any(r["mode"]==m for r in rows))
    for mode in modes:
        config=[(r["nodes"],r["quadrature"],r["steps"]) for r in rows if r["mode"]==mode]
        expected=[(24,48,1)] if quick else [(24,48,2),(48,96,2),(48,96,4)]
        if config!=expected:raise ValueError("comparison configuration incomplete")
    if len(modes)==2:
        fine={mode:[r for r in rows if r["mode"]==mode][-1] for mode in modes}
        result["native_candidate_fine"]=diff(fine["candidate"],fine["native"])
        if max(abs(v) for v in result["native_candidate_fine"].values())>5e-3:
            raise ValueError("native candidate comparison unresolved")
    if not quick:
        for mode in modes:
            coarse,mesh,time=[r for r in rows if r["mode"]==mode]
            result[mode+"_spatial"]=diff(mesh,coarse)
            result[mode+"_temporal"]=diff(time,mesh)
            if max(abs(v) for k in (mode+"_spatial",mode+"_temporal") for v in result[k].values())>1e-3:
                raise ValueError("mesh/time refinement unresolved")
    return result


def execute(source,compiler,args,cc,quick=False,mode_filter="both"):
    with tempfile.TemporaryDirectory(prefix="pc-coupled-") as tmp:
        root=Path(tmp);compile_drivers(root,source,compiler,args,cc)
        with Native(root/"total") as native:
            for r,t,x in ((60,9e6,.7),(140,15e6,.7),(100,12e6,.69)):
                a=native(r,t,x);b=exact_density(root/"total",r,t,native_inventory(x))
                if max(abs(a[k]/b[k]-1) for k in ("pressure","energy","entropy","gamma1"))>1e-12:
                    raise ValueError("persistent native source mismatch")
            ev=lambda r,t:native(r,t,X0)
            s=ev(RC0,TC0)["entropy"]
            tb=solve_temp(ev,RB0,s,TC0*(RB0/RC0)**(2/3));pb=ev(RB0,tb)["pressure"]
            target=float(solve_native(Table(ev,RB0,tb,96,rho_max=RHO_MAX),RC0)["mass"])
            rows=[]
            configs=((24,48,1),) if quick else ((24,48,2),(48,96,2),(48,96,4))
            for mode,fn in (("candidate",candidate),("native",native)):
                if mode_filter not in ("both",mode):continue
                for n,q,steps in configs:
                    rows.append(run_track(Factory(fn,mode,pb,target,n,q),tb,steps))
            return dict(scope="manufactured pressure-confined hot fully mixed bare reduced pp-I track; no surface luminosity",
              source_sha256=SOURCE_SHA256,mass=target,pressure_boundary=pb,temperature_boundary_initial=tb,
              duration_s=DURATION,neutral_atomic_q_per_ppi_mev=2*net_q("native"),
              full_ionization_q_minus_neutral_ev=IONIZATION_OFFSET_EV,
              applied_ionization_shift=False,rows=rows,comparisons=verify_results(rows,quick))


def combine_reports(candidate_report,native_report):
    """Combine complete independent mode runs only with identical fixture metadata."""
    cr,nr=(dict(candidate_report),dict(native_report))
    cand=cr.pop("rows");native=nr.pop("rows")
    cr.pop("comparisons");nr.pop("comparisons")
    if cr!=nr or cr.get("source_sha256")!=SOURCE_SHA256:
        raise ValueError("independent fixture/source metadata mismatch")
    if any(r["mode"]!="candidate" for r in cand) or any(r["mode"]!="native" for r in native):
        raise ValueError("mixed or wrong mode report")
    if len(cand)!=3 or len(native)!=3:raise ValueError("refinement incomplete")
    rows=cand+native
    return dict(**cr,rows=rows,comparisons=verify_results(rows,False))


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("source",type=Path,nargs="?")
    p.add_argument("--compiler",default="gfortran");p.add_argument("--compiler-arg",action="append",default=[])
    p.add_argument("--cc",default="gcc");p.add_argument("--quick",action="store_true")
    p.add_argument("--mode",choices=("both","candidate","native"),default="both")
    p.add_argument("--combine",nargs=2,type=Path,metavar=("CANDIDATE","NATIVE"))
    p.add_argument("--output",required=True,type=Path);a=p.parse_args()
    if a.combine:
        if a.source or a.quick or a.mode!="both":p.error("combine only complete distinct mode reports")
        r=combine_reports(*(json.loads(v.read_text()) for v in a.combine))
    else:
        if a.source is None:p.error("exact caller-owned source required")
        authenticate(a.source)
        r=execute(a.source,a.compiler,a.compiler_arg,a.cc,a.quick,a.mode)
    a.output.write_text(json.dumps(r,indent=2,allow_nan=False)+"\n")
