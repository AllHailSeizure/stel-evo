"""Separate predeclared static source-to-source IVP, not a stellar track."""
import argparse
from hashlib import sha256
import json
import math
import tempfile
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp, trapezoid
from verify_primordial_static_sphere import (
    SourceGrid, pressure_shoot, free_state, native_states, COMP, TC_SEED, X,
    ARAD, C, G, SIGMA_SB_CGS, PrimordialOpacityBridge, opacity_reference,
    independent_opal, independent_opacity_blend, compile_probe, FREE_SHA,
)
PC=3.5565361686099453e9
TC=200000.
PB=23720.694582993085
EPS=1.
# Scale values are numerical conditioning only, not physical constraints.
MSCALE=3.874556521912064e33
RSCALE=101311208829.12183
SEED=dict(pc=PC,PB=PB,M=MSCALE,R=RSCALE)


def state(table, opacity, p, t):
    q=table.local(p,t)
    k=opacity(q["rho"],t)
    if not math.isfinite(k) or k<=0:raise ValueError("invalid opacity")
    rad=3*k*p*EPS/(16*math.pi*ARAD*C*G*t**4)
    return q,rad,min(rad,q["nabla_ad"])


def radius_ivp(table,opacity,tol):
    """Independent radius IVP in logarithmic pressure/T, with pressure event."""
    q,rad,grad=state(table,opacity,PC,TC)
    rho=q["rho"]
    rs=math.sqrt(PC/(4*math.pi*G*rho**2))
    ms=4*math.pi*rho*rs**3
    x0=1e-5
    def ode(x,y):
        m,lp,lt=y
        if m<=0 or x<=0:raise ValueError("nonpositive mass/radius")
        p=PC*math.exp(lp);t=TC*math.exp(lt)
        q,_,grad=state(table,opacity,p,t)
        dlp=-m*q["rho"]/(x*x*rho)*PC/p
        return [x*x*q["rho"]/rho,dlp,grad*dlp]
    def event(x,y):return y[1]-math.log(PB/PC)
    event.terminal=True;event.direction=-1
    sol=solve_ivp(ode,(x0,100),[x0**3/3,-x0*x0/6,-grad*x0*x0/6],
                  method="Radau",rtol=tol,atol=[tol*1e-8,tol*1e-3,tol*1e-3],
                  max_step=.03,dense_output=True,events=event)
    if not sol.success or len(sol.t_events[0])!=1:raise ValueError("finite pressure boundary not reached")
    end=sol.t_events[0][0]
    def evaluate(n):
        x=np.linspace(x0,end,n);m,lp,lt=sol.sol(x)
        return x*rs,m*ms,PC*np.exp(lp),TC*np.exp(lt)
    return evaluate


def pressure_ivp(table,opacity,tol):
    _,sol,data=pressure_shoot(table,opacity,SEED,EPS,[0.,math.log(TC/TC_SEED)],tol)
    def evaluate(n):
        xi=np.linspace(1e-4,data["edge"],n)
        z,m,lt=sol.sol(xi)
        return z*RSCALE,m*MSCALE,PC*np.exp(-xi*xi),TC*np.exp(lt)
    return evaluate


def diagnostics(profile,table,opacity,n):
    r,m,p,t=profile(n)
    qs=[state(table,opacity,float(pp),float(tt)) for pp,tt in zip(p,t)]
    rho=np.array([q[0]["rho"] for q in qs]);u=np.array([q[0]["energy"] for q in qs])
    g1=np.array([q[0]["gamma1"] for q in qs])
    rad=np.array([q[1] for q in qs]);grad=np.array([q[2] for q in qs])
    if not (np.all(np.diff(r)>0) and np.all(np.diff(m)>0) and np.all(np.diff(p)<0) and np.all(np.diff(t)<0)):
        raise ValueError("nonmonotone structure")
    # Use integral ledgers, rather than ill-conditioned point differences near centre.
    mass=float(4*math.pi*trapezoid(rho*r*r,r)+m[0])
    pressure=float(trapezoid(G*m*rho/r**2,r))
    heat=float(EPS*(m[-1]-m[0])+EPS*m[0])
    internal=float(trapezoid(u,m)+u[0]*m[0])
    grav=float(trapezoid(-G*m/r,m))
    virial=float(3*trapezoid(p/rho,m)+grav-4*math.pi*r[-1]**3*PB)
    f=EPS*m/(4*math.pi*r*r)
    fconv=f*(1-grad/rad)
    cap=rho*(g1*p/rho)**1.5
    return dict(mass_g=float(m[-1]),radius_cm=float(r[-1]),boundary_t=float(t[-1]),
        pressure_relative=float(p[-1]/PB-1),mass_integral_relative=mass/m[-1]-1,
        hydrostatic_integral_relative=pressure/(p[0]-PB)-1,
        heat_erg_s=heat,internal_erg=internal,gravitational_erg=grav,
        finite_surface_virial=virial/abs(grav),max_convective_flux_over_rho_cs3=float(max(fconv/cap)),
        surface_flux_over_blackbody=float(f[-1]/(SIGMA_SB_CGS*t[-1]**4)),
        min_gradient=float(min(grad)),max_gradient=float(max(grad)),
        radiative_samples=int(sum(rad<grad+1e-14)),convective_samples=int(sum(rad>grad+1e-14)),
        min_rho=float(min(rho)),max_rho=float(max(rho)),
        logR_min=float(min(np.log10(rho)-3*np.log10(t)+18)),
        logR_max=float(max(np.log10(rho)-3*np.log10(t)+18)))


def grid(direct,n):
    lt=np.linspace(4.,5.4,n);lr=np.linspace(-2.15,-.45,n)
    data=np.empty((n,n,len(SourceGrid.names)))
    for i,t in enumerate(lt):
        points=[(10**(r+3*t-18),10**t) for r in lr]
        values=direct(points)
        data[i]=[[q[k] for k in SourceGrid.names] for q in values]
    if not np.isfinite(data).all() or np.any(data[:,:,0]<=0) or np.any(np.diff(data[:,:,0],axis=1)<=0):
        raise ValueError("invalid source grid")
    return SourceGrid(lt,lr,data)


def local_withheld(profile, table, direct):
    r,m,p,t=profile(53)
    rho=np.array([table.local(pp,tt)["rho"] for pp,tt in zip(p,t)])
    points=list(zip(rho[1::2],t[1::2]))
    vals=direct(points)
    out=[]
    for n,(rr,tt),a in zip(range(1,len(p),2),points,vals):
        q=table.local(p[n],tt)
        # Direct pressure check at independently interpolated density and physical T.
        out.append([a["pressure"]/p[n]-1,
             (q["energy"]-a["energy"])/max(abs(q["energy"]),abs(a["energy"])),
             q["gamma1"]/a["gamma1"]-1,q["nabla_ad"]/a["nabla_ad"]-1])
    return dict(samples=len(out),maximum_absolute=dict(zip(
        ("pressure","energy","gamma1","nabla_ad"),map(float,np.max(np.abs(out),axis=0)))))


def compare_profiles(a,b):
    # Common fractional mass locations; physical R,P,T, not morphology fitting.
    target=np.linspace(.001,.999,101)
    def norm(prof):
        r,m,p,t=prof(4097)
        return [np.interp(target,m/m[-1],q) for q in (r,p,t)]
    x,y=norm(a),norm(b)
    return dict(zip(("radius","pressure","temperature"),map(lambda q:float(max(abs(q[0]/q[1]-1))),zip(x,y))))


def verify(archive,driver,low,high,source,compiler,args,cc):
    if sha256(archive.read_bytes()).hexdigest()!=FREE_SHA:raise ValueError("wrong source FreeEOS archive")
    b=PrimordialOpacityBridge(low,high)
    candidate=lambda r,t:b.evaluate(r,t,COMP).kappa_cgs
    l=opacity_reference(low,0.);h=independent_opal(high)
    independent=lambda r,t:independent_opacity_blend(l,h,X,r,t)
    result={}
    profiles={}
    with tempfile.TemporaryDirectory() as directory:
        work=Path(directory)
        compile_probe(source,work,compiler,args,cc)
        for name,solver,kap,source_query,levels in (
                ("freeeos",pressure_ivp,candidate,lambda points:[free_state(driver,r,t) for r,t in points],(31,61)),
                ("nata",radius_ivp,independent,lambda points:native_states(work,points),(41,81))):
            results=[]
            for n in levels:
                table=grid(source_query,n)
                p=solver(table,kap,2e-8)
                d=diagnostics(p,table,kap,2049)
                d["source_grid_nodes"]=n*n
                d["withheld"]=local_withheld(p,table,source_query)
                results.append(d)
            # Tight integration and denser independent integral quadrature, same EOS grid.
            fine=solver(table,kap,2e-9)
            d=diagnostics(fine,table,kap,4097)
            keys=("mass_g","radius_cm","boundary_t","internal_erg","gravitational_erg")
            ref={k:abs(results[0][k]/results[1][k]-1) for k in keys}
            integration={k:abs(results[1][k]/d[k]-1) for k in keys}
            if max(ref.values())>.01 or max(integration.values())>1e-5:
                raise ValueError("unresolved source mesh or integration sensitivity")
            for k in ("pressure_relative","mass_integral_relative","hydrostatic_integral_relative","finite_surface_virial"):
                if abs(d[k])>1e-5:raise ValueError("unresolved integral ledger "+k)
            if d["max_convective_flux_over_rho_cs3"]>=1:raise ValueError("supercritical convective flux control")
            if max(results[-1]["withheld"]["maximum_absolute"].values())>.02:
                raise ValueError("unresolved local interpolation")
            result[name]=dict(levels=results,fine=d,source_grid_refinement=ref,integration_refinement=integration)
            profiles[name]=fine
        cross={k:abs(result["freeeos"]["fine"][k]/result["nata"]["fine"][k]-1) for k in keys}
        if max(cross.values())>.02:raise ValueError("cross-source scalar comparison unresolved")
        result["cross_source"]=cross
        result["cross_source_profile"]=compare_profiles(profiles["freeeos"],profiles["nata"])
        if max(result["cross_source_profile"].values())>.03:raise ValueError("cross-source profile unresolved")
        # Entirely out-of-corridor states must fail, independently of interpolants.
        for pp,tt in ((PC,TC*10),(PB*1e-10,TC),(PB,1000.)):
            try:table.local(pp,tt)
            except ValueError:continue
            raise ValueError("unsupported source state admitted")
    return dict(scope="manufactured pressure-confined static IVP; not fixed-mass M3, atmosphere or stellar evolution",
                fixed=dict(central_pressure=PC,central_temperature=TC,boundary_pressure=PB,epsilon=EPS,
                           X=X,Y=1-X,Z=0),freeeos_archive_sha256=FREE_SHA,results=result)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    for arg in ("archive","driver","low","high","source"):parser.add_argument(arg,type=Path)
    parser.add_argument("--compiler",default="gfortran")
    parser.add_argument("--compiler-arg",action="append",default=[])
    parser.add_argument("--cc",default="gcc")
    parser.add_argument("--output",type=Path,required=True)
    a=parser.parse_args()
    report=verify(a.archive,a.driver.resolve(),a.low,a.high,a.source.resolve(),a.compiler,a.compiler_arg,a.cc)
    with a.output.open("w",encoding="utf-8",newline="\n") as f:
        json.dump(report,f,indent=2,sort_keys=True,allow_nan=False);f.write("\n")
