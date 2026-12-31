"""Research-only static primordial sphere with actual independent native EOS.

Hydrostatic/energy/radiative+efficient-convective transport through an
explicit finite pressure and temperature matching surface. No nuclear
evolution, atmosphere, calibration, or mixed-composition M3 claim.
"""
import argparse
from hashlib import sha256
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq

from stel_evo.microphysics import (
    Composition,G_CGS as G,A_RAD_CGS as ARAD,C_CGS as C,SIGMA_SB_CGS,
)
from stel_evo.hydrogen import Abundances
from stel_evo.freeeos_mapping import FrozenFreeEosMixture
from stel_evo.primordial_bridge import PrimordialOpacityBridge,OPAL_SHA256,X,Y
from verify_freeeos_reference import evaluate as free_eos, ARCHIVE_SHA256 as FREE_SHA, identity
from verify_molecular_reference import compile_probe
from verify_primordial_multilayer import mapped_native
from verify_primordial_envelope_domain import opacity_reference
from verify_primordial_bridge import independent_opal,independent_opacity_blend

# Exact upstream FreeEOS 2.2.1 constants and H2 dissociation wavenumber;
# use source neutral atomic molecular zero shift per baryonic gram.
FREE_GAUGE=X*.5*6.6260693e-27*2.99792458e10*6.0221415e23*3.61183e4
MIX=FrozenFreeEosMixture(Abundances.from_mass_fractions({"p":X,"he4":Y}))
COMP=Composition(X,Y,0.)
TB=4500.;RB_SEED=8e-8;TC_SEED=1e7
EPS_FINAL=1.
RHO_MIN=1e-10;RHO_MAX=200.
LOGT_MIN=3.60;LOGT_MAX=7.30;LOGR_MIN=-8.;LOGR_MAX=1.
X0=1e-3


def free_state(driver,r,t):
    ra=MIX.density_to_atomic_reference(r)
    q=free_eos(driver,ra,t,MIX.eps,mode=1)
    if abs(q["rho"]/ra-1)>1e-6:raise ValueError("source FreeEOS density mismatch")
    check=identity(q,ra,t)
    if max(check["Maxwell_abs"],check["Gamma1_abs"],check["entropyCv_rel"])>1e-3:
        raise ValueError("source FreeEOS thermodynamic identity failed")
    return dict(pressure=q["pressure"],energy=MIX.specific_to_baryonic(q["energy"])-FREE_GAUGE,
            entropy=MIX.specific_to_baryonic(q["entropy"]),gamma1=q["gamma1"],nabla_ad=q["nabla_ad"],
            chi_rho=q["chi_rho"],chi_t=q["chi_t"],cv=MIX.specific_to_baryonic(q["cv"]))


def native_states(work,states):
    # Actual native source derivatives; use mapped baryonic energy and
    # density consistently. No independently interpolated derivatives.
    h=1e-4;requests=[]
    for r,t in states:
        requests.extend([(r,t),(r,t*math.exp(h)),(r,t*math.exp(-h)),(r*math.exp(h),t),(r*math.exp(-h),t)])
    a=mapped_native(work,requests);result=[]
    for i,(r,t) in enumerate(states):
        q,tp,tm,rp,rm=a[5*i:5*i+5]
        cv=(tp["energy"]-tm["energy"])/(2*h*t)
        cr=math.log(rp["pressure"]/rm["pressure"])/(2*h)
        ct=math.log(tp["pressure"]/tm["pressure"])/(2*h)
        if not all(math.isfinite(v) and v>0 for v in (cv,cr,ct,q["pressure"])):
            raise ValueError("native EOS derivative unstable")
        g3=q["pressure"]*ct/(r*t*cv);g1=cr+ct*g3
        maxwell=abs(r*(rp["energy"]-rm["energy"])/(2*h)/q["pressure"]-(1-ct))
        if not 0<g3/g1<1 or maxwell>.02:
            raise ValueError("native EOS derivative consistency outside research guard")
        result.append(dict(pressure=q["pressure"],energy=q["energy"],entropy=q["entropy"],
            gamma1=g1,nabla_ad=g3/g1,chi_rho=cr,chi_t=ct,cv=cv,native_maxwell=maxwell))
    return result


class SourceGrid:
    """Piecewise bilinear true-source data in logT and opacity logR.

    Missing source states are explicit NaNs, and cannot support a query.
    Pressure inversion uses only four accepted surrounding cells, not
    pressure or temperature extrapolation. U and gradients are source
    interpolation diagnostics, not independent thermodynamic potentials.
    """
    names=("pressure","energy","entropy","gamma1","nabla_ad")
    def __init__(self,lt,lr,data):
        self.lt=np.asarray(lt);self.lr=np.asarray(lr);self.data=np.asarray(data)
        if self.data.shape!=(len(lt),len(lr),len(self.names)):
            raise ValueError("invalid source state grid")
        if (len(self.lt)<2 or len(self.lr)<2 or not np.isfinite(self.lt).all() or not np.isfinite(self.lr).all()
                or np.any(np.diff(self.lt)<=0) or np.any(np.diff(self.lr)<=0)):
            raise ValueError("invalid source grid axes")
        self.lp=np.log(self.data[:,:,0])
    def local(self,p,t):
        if not p>0 or not t>0:raise ValueError("positive local P,T required")
        lt=math.log10(t)
        if not self.lt[0]<=lt<=self.lt[-1]:raise ValueError(f"source temperature outside grid {lt}")
        i=min(len(self.lt)-2,np.searchsorted(self.lt,lt,side="right")-1)
        w=(lt-self.lt[i])/(self.lt[i+1]-self.lt[i])
        # Identify supported adjacent logR nodes with both T corners.
        a=(1-w)*self.lp[i]+w*self.lp[i+1]
        logp=math.log(p)
        finite=np.isfinite(a[:-1])&np.isfinite(a[1:])
        valid=np.flatnonzero(finite&(a[:-1]<=logp)&(a[1:]>=logp)&(a[1:]>a[:-1]))
        if not len(valid):
            raise ValueError(f"pressure inversion outside verified source cells T={t:.6g},P={p:.6g}")
        j=int(valid[0])
        if len(valid)>1 and not np.all(np.diff(valid)==1):
            raise ValueError("nonunique pressure inversion")
        q=(logp-a[j])/(a[j+1]-a[j])
        cube=self.data[i:i+2,j:j+2]
        if not np.isfinite(cube).all():raise ValueError("missing source EOS corner")
        # Linear log opacity coordinate is exact pressure inversion of
        # the bilinear logP interpolant. Source thermodynamic outputs
        # are independently interpolated for this numerical experiment.
        v=(1-w)*cube[0]+w*cube[1];z=(1-q)*v[0]+q*v[1]
        lr=(1-q)*self.lr[j]+q*self.lr[j+1]
        rho=10**(lr+3*lt-18)
        if not RHO_MIN<=rho<=RHO_MAX:raise ValueError("source density outside admitted physical box")
        return dict(rho=rho,energy=float(z[1]),entropy=float(z[2]),gamma1=float(z[3]),nabla_ad=float(z[4]))


def grid_axes(nt,nr):
    return np.linspace(LOGT_MIN,LOGT_MAX,nt),np.linspace(LOGR_MIN,LOGR_MAX,nr)


def grid_build(nt,nr,direct):
    lt,lr=grid_axes(nt,nr)
    data=np.full((nt,nr,len(SourceGrid.names)),np.nan);states=[];indices=[]
    for i,t in enumerate(lt):
        for j,r in enumerate(lr):
            rho=10**(r+3*t-18);T=10**t
            if RHO_MIN<=rho<=RHO_MAX:
                states.append((rho,T));indices.append((i,j))
    values=direct(states)
    if len(values)!=len(states):raise ValueError("source query count mismatch")
    rejected=0
    for (i,j),q in zip(indices,values):
        if q is None:rejected+=1;continue
        if min(q["pressure"],q["gamma1"],q["nabla_ad"])<=0 or not q["nabla_ad"]<1:raise ValueError("invalid source grid row")
        data[i,j]=[q[k] for k in SourceGrid.names]
    return SourceGrid(lt,lr,data),dict(admitted=len(states)-rejected,source_rejected=rejected,
        density_outside=nt*nr-len(states))


def seed_isentrope(driver,opacity,n=64):
    """Mathematical hydrostatic isentrope used only as continuation seed."""
    edge=free_state(driver,RB_SEED,TB);ss=edge["entropy"];PB=edge["pressure"]
    ts=np.geomspace(TB,TC_SEED,n);rs=[RB_SEED];qs=[edge]
    for t in ts[1:]:
        prev=rs[-1]
        r=math.exp(brentq(lambda z:free_state(driver,math.exp(z),t)["entropy"]/ss-1,
                math.log(prev*.8),math.log(min(RHO_MAX,prev*40)),xtol=2e-12))
        q=free_state(driver,r,t)
        if abs(q["entropy"]/ss-1)>1e-8:raise ValueError("seed entropy failed")
        opacity(r,t) # strict actual source
        rs.append(r);qs.append(q)
    lr=np.log(rs);lp=PchipInterpolator(lr,np.log([q["pressure"] for q in qs]))
    lt=PchipInterpolator(lr,np.log(ts));pc=qs[-1]["pressure"];rc=rs[-1];lrc=math.log(rc)
    rs0=math.sqrt(pc/(4*math.pi*G*rc**2));ms0=4*math.pi*rc*rs0**3
    lo=math.log(RB_SEED/rc);gp=lp.derivative()
    def ode(x,z):
        v,m=z;rr=min(lrc,max(lr[0],lrc+min(0.,max(lo,v))))
        return [-m*math.exp(rr-lrc)/(x*x*float(gp(rr))*math.exp(float(lp(rr)))/pc),x*x*math.exp(rr-lrc)]
    def event(x,z):return z[0]-lo
    event.terminal=True;event.direction=-1
    x0=1e-5
    sol=solve_ivp(ode,(x0,30),[-x0*x0/(6*float(gp(lrc))),x0**3/3],
        method="DOP853",rtol=1e-9,atol=1e-12,events=event,dense_output=True,max_step=.05)
    if not sol.success or len(sol.t_events[0])!=1:raise ValueError("seed hydrostatic sphere failed")
    outer=float(sol.t_events[0][0]);ve=float(sol.y_events[0][0,1])
    M=ms0*ve;R=rs0*outer
    # Radius coordinate resolves the steep outer pressure drop much better
    # than uniform mass coordinate near m/M=1.
    x=np.unique(np.r_[np.linspace(X0,1,161),1-np.geomspace(1e-6,.2,100),X0,1.])
    x=x[(x>=X0)&(x<=1)]
    v,m=sol.sol(outer*x)
    logrs=np.clip(lrc+v,lr[0],lrc)
    p=np.exp(lp(logrs));t=np.exp(lt(logrs));h=m/(ve*x**3)
    return dict(M=M,R=R,PB=PB,rc=rc,pc=pc,x=x,y=np.vstack((np.log(h),np.log(p/pc),np.log(t/TC_SEED))))


def build_free_grid(driver,n,cache):
    def direct(states):
        out=[]
        for r,t in states:
            if (r,t) not in cache:
                try:cache[(r,t)]=free_state(driver,r,t)
                except (ValueError,OverflowError):cache[(r,t)]=None
            out.append(cache[(r,t)])
        return out
    return grid_build(n,n,direct)


def pressure_shoot(table,opacity,seed,eps,logcentral,tol=2e-8):
    """Outward regularized sqrt-log-pressure coordinate, exact boundary."""
    M,R=seed["M"],seed["R"]
    if not math.isfinite(eps) or eps<0 or not math.isfinite(tol) or tol<=0:raise ValueError("invalid heating or integration tolerance")
    pc=seed["pc"]*math.exp(float(logcentral[0]));tc=TC_SEED*math.exp(float(logcentral[1]))
    if pc<=seed["PB"]:raise ValueError("central pressure below boundary")
    q=table.local(pc,tc);rc=q["rho"]
    kap=opacity(rc,tc);rad=3*kap*pc*eps/(16*math.pi*ARAD*C*G*tc**4)
    grad=min(rad,q["nabla_ad"])
    xi0=1e-4
    r0=math.sqrt(3*pc*xi0**2/(2*math.pi*G*rc**2))
    m0=4*math.pi*rc*r0**3/3
    edge=math.sqrt(math.log(pc/seed["PB"]))
    def ode(xi,y):
        z,eta,lt=y
        p=pc*math.exp(-xi*xi);t=tc*math.exp(lt)
        if z<=0 or eta<=0:raise ValueError("invalid radius/mass during shooting trial")
        q=table.local(p,t);kap=opacity(q["rho"],t)
        rad=3*kap*p*eps/(16*math.pi*ARAD*C*G*t**4)
        return [2*xi*p*R*z*z/(G*M*eta*q["rho"]),
                8*math.pi*xi*p*R**4*z**4/(G*M*M*eta),
                -2*xi*min(rad,q["nabla_ad"])]
    sol=solve_ivp(ode,(xi0,edge),[r0/R,m0/M,-grad*xi0**2],method="DOP853",
          rtol=tol,atol=[tol*1e-3,tol*1e-6,tol*1e-3],max_step=.04,dense_output=True)
    if not sol.success:raise ValueError("pressure shooting failed")
    z,m,lt=sol.y[:,-1]
    if min(z,m)<=0:raise ValueError("invalid outer solution")
    res=np.array([math.log(m),math.log(tc/TB)+lt])
    return res,sol,dict(pc=pc,tc=tc,rc=rc,R=R*z,M=M*m,T=tc*math.exp(lt),edge=edge)


def match_pressure_shoot(table,opacity,seed,eps,guess,tol=2e-9,preflight_warm=False):
    """Damped shooting Newton; out-of-domain trials rejected, not evaluated."""
    v=np.array(guess,dtype=float)
    def f(q):return pressure_shoot(table,opacity,seed,eps,q,tol)
    for _ in range(22):
        residual,sol,data=f(v)
        norm=float(max(abs(residual)))
        print("shoot iteration",eps,_,norm,flush=True)
        if norm<2e-7:return v,sol,data
        cols=[]
        for k in range(2):
            step=np.zeros(2);step[k]=1e-4 if norm<1e-4 else 1e-3
            try:off=f(v+step)[0];cols.append((off-residual)/step[k])
            except (ValueError,OverflowError):
                off=f(v-step)[0];cols.append((residual-off)/step[k])
        delta=np.linalg.solve(np.column_stack(cols),-residual)
        n=max(abs(delta))
        if n>.2:delta*=.2/n
        for j in range(12):
            trial=v+delta/(2**j)
            try:q=f(trial)[0]
            except (ValueError,OverflowError):continue
            if max(abs(q))<norm:v=trial;break
        else:
            if preflight_warm and eps>EPS_FINAL and norm<1e-4:
                print("approximate domain-admitted warm seed only",eps,residual,flush=True)
                return v,sol,data
            raise ValueError(f"no domain-admitted residual-reducing shooting step eps={eps} residual={residual}")
    raise ValueError("pressure shooting Newton did not converge")


def preflight(driver,low,high):
    bridge=PrimordialOpacityBridge(low,high)
    opacity=lambda r,t:bridge.evaluate(r,t,COMP).kappa_cgs
    seed=seed_isentrope(driver,opacity)
    print("SEED", {k:v for k,v in seed.items() if k not in ("x","y")},flush=True)
    tab,info=build_free_grid(driver,41,{})
    print("GRID",info,flush=True)
    np.savez("preflight-free-grid.npz",lt=tab.lt,lr=tab.lr,data=tab.data)
    Path("preflight-seed.json").write_text(json.dumps({k:v.tolist() if isinstance(v,np.ndarray) else v for k,v in seed.items()}))
    v=np.zeros(2)
    steps=[]
    for eps in (400.,350.,300.,250.,200.,175.,150.,125.,100.,80.,70.,60.,50.,40.,30.,20.,15.,10.,7.,5.,3.,2.,EPS_FINAL):
        v,sol,data=match_pressure_shoot(tab,opacity,seed,eps,v,tol=2e-8 if eps>EPS_FINAL else 2e-9,preflight_warm=True)
        print("SHOOT",eps,"central",v,"state",data,flush=True)
        steps.append(dict(eps=eps,central=v.tolist(),state=data))
        Path("preflight-progress.json").write_text(json.dumps(steps))

    return seed,sol,data


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("archive",type=Path);p.add_argument("driver",type=Path)
    p.add_argument("low",type=Path);p.add_argument("high",type=Path)
    a=p.parse_args()
    if sha256(a.archive.read_bytes()).hexdigest()!=FREE_SHA:raise ValueError("FreeEOS source archive checksum")
    preflight(a.driver.resolve(),a.low,a.high)
