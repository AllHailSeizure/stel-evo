"""Archived-boundary finite-volume core BVP: independent seed vs initialization control."""
import argparse
from collections import OrderedDict
import json
import math
from pathlib import Path
import numpy as np
from scipy.integrate import solve_bvp,cumulative_trapezoid
from scipy.optimize import least_squares
from verify_mesa_finite_core import (
    Profile,SourceEOS,SourceOpacity,source_grid,G,C,CRAD,OLD_AUDIT_PINS,GRID_SHA,
    ZONES_SHA,maxabs,
)
from verify_mesa_profile_opacity import SOURCE_PINS
from verify_mesa_core_profile import OLD_COMMIT,PROFILE_SHA,verify_versions
from verify_mesa_builder_constraints import authenticate

EPS=1e-8
EVALUATION_CAP=40
RESIDUAL_TOL=1e-7
SOLVER_TOL=1e-9
DIFF_STEP=1e-5


def q_bounds(t):
    t=np.asarray(t,dtype=float)
    # Intersect the existing q/rho/R source bounds at given logT.
    lo=np.maximum.reduce([np.full_like(t,-1.25),11.75-2*t,t-8.])+EPS
    hi=np.minimum.reduce([np.full_like(t,-.18),14.3-2*t,t-7.1])-EPS
    return lo,hi


def encode(lr,lt):
    lr=np.asarray(lr);lt=np.asarray(lt);q=lr-2*lt+12;lo,hi=q_bounds(lt);f=(q-lo)/(hi-lo)
    good=(lt>6.5+EPS)&(lt<7.3-EPS)&(f>EPS)&(f<1-EPS)&np.isfinite(f)&(hi>lo)
    if not np.all(good):
        bad=np.flatnonzero(~good);raise ValueError(f"seed outside existing source support at {len(bad)} cells; first cell {bad[0]} lr={lr[bad[0]]} lt={lt[bad[0]]} q={q[bad[0]]}")
    return f,lt


def decode(f,t):
    lo,hi=q_bounds(t)
    if not np.all((f>=EPS)&(f<=1-EPS)&(t>=6.5+EPS)&(t<=7.3-EPS)&(hi>lo)):
        raise ValueError("BVP state outside original source parameter support")
    q=lo+f*(hi-lo);return q+2*t-12,t


def split_three(inner,faces,mids):
    """Original midpoints are middle thirds; truncate last shell at second third."""
    inner_f=[];face_f=[];mid_f=[];parents=[];centers=[];complete=[]
    for i,(a,b) in enumerate(zip(inner,faces)):
        edges=np.linspace(a,b,4);n=2 if i==len(inner)-1 else 3
        for k in range(n):
            inner_f.append(edges[k]);face_f.append(edges[k+1]);mid_f.append(mids[i] if k==1 else (edges[k]+edges[k+1])/2);parents.append(i)
            if k==1:centers.append(len(mid_f)-1)
            if k==2:complete.append(len(mid_f)-1)
    return tuple(np.asarray(a) for a in (inner_f,face_f,mid_f,parents,centers,complete))


class Mesh:
    def __init__(self,p,refined=False):
        self.original=p;self.refined=refined
        if refined:
            self.inner,self.faces,self.mids,parents,self.centers,self.complete=split_three(p.inner,p.faces,p.mids)
        else:
            self.inner,self.faces,self.mids=p.inner,p.faces,p.mids;parents=np.arange(len(p.rows));self.centers=parents;self.complete=parents
        self.parents=parents;self.rows=p.rows[parents];self.comp=[p.comp[i] for i in parents];self.heat=p.heat[parents]
        self.dm=(self.faces-self.inner)*p.mass;self.dmm=np.diff(self.mids)*p.mass
        self.w=self.dm[1:]/(self.dm[:-1]+self.dm[1:]);self.r0=p.ri[0];self.L0=p.li[0]
        self.Lface=self.L0+np.cumsum(self.dm*self.heat);self.Lmid=np.r_[self.L0,self.Lface[:-1]]+.5*self.dm*self.heat
        self.Pout=float(p.rows[-1]["pressure"]);self.Tout=float(p.rows[-1]["temperature"])
        self.mass=p.mass;self.rs=p.rs
        if not np.array_equal(self.mids[self.centers],p.mids):raise ValueError("refinement lost original midpoint coordinates")
        if not np.all(self.dm>0) or not np.array_equal(self.inner[1:],self.faces[:-1]):raise ValueError("invalid staggered finite-volume mesh")

    def geometry(self,rho):
        volume=np.cumsum(self.dm/rho)+4*math.pi/3*self.r0**3
        rf=(3*volume/(4*math.pi))**(1/3);ri=np.r_[self.r0,rf[:-1]];rm=((rf**3+ri**3)/2)**(1/3)
        return ri,rf,rm

    def face_equations(self,P,T,K,ad,rf):
        w=self.w;Pf=w*P[:-1]+(1-w)*P[1:];Tf=w*T[:-1]+(1-w)*T[1:];kf=w*K[:-1]+(1-w)*K[1:];adf=w*ad[:-1]+(1-w)*ad[1:]
        grad=3*kf*self.Lface[:-1]*Pf/(16*math.pi*CRAD*C*G*self.faces[:-1]*self.mass*Tf**4)
        if np.any((grad<=0)|(grad>=adf)):
            bad=int(np.flatnonzero((grad<=0)|(grad>=adf))[0]);raise ValueError(f"left frozen radiative source assumption parent zone {int(self.rows[bad]['zone'])}")
        hydro=-G*(self.faces[:-1]*self.mass)*self.dmm/(4*math.pi*rf[:-1]**4);temp=grad*hydro/Pf
        return hydro,temp,Tf,grad,adf

    def residual(self,P,T,K,ad,rf,eliminated):
        hydro,temp,Tf,grad,adf=self.face_equations(P,T,K,ad,rf)
        r=np.r_[(np.diff(P)-hydro)/abs(hydro),(np.diff(T)/Tf-temp)/abs(temp)]
        if not eliminated:r=np.r_[r,math.log(P[-1]/self.Pout),math.log(T[-1]/self.Tout)]
        if not np.isfinite(r).all():raise ValueError("nonfinite BVP physical residual")
        return r


def polytrope_seed(mesh,eos):
    _,_,rhoout,_=eos.invert(mesh.Pout,mesh.Tout,mesh.comp[-1]);K=mesh.Pout/rhoout**(4/3)
    mass=np.r_[mesh.inner[0],mesh.mids];u0=(mesh.r0/mesh.rs)**3;M=mesh.mass;rs=mesh.rs
    # Independent fixed n=3 hydrostatic seed. Numerical starting guess uses
    # only endpoint data and a fixed 8× outer density scale, not target fields.
    u=u0+3*M*(mass-mass[0])/(4*math.pi*rs**3*8*rhoout)
    g=G*M*M*mass/(4*math.pi*rs**4*u**(4/3));integ=cumulative_trapezoid(g,mass,initial=0);pressure=mesh.Pout+(integ[-1]-integ)
    def fun(m,y):
        u=np.exp(y[0]);P=np.exp(y[1]);rho=(P/K)**.75
        return np.vstack((3*M/(4*math.pi*rs**3*rho*u),-G*M*M*m/(4*math.pi*rs**4*u**(4/3)*P)))
    def bc(a,b):return np.array([a[0]-math.log(u0),b[1]-math.log(mesh.Pout)])
    poly=solve_bvp(fun,bc,mass,np.vstack((np.log(u),np.log(pressure))),tol=1e-5,max_nodes=1500)
    if not poly.success:raise ValueError("independent n=3 boundary seed did not converge")
    _,lp=poly.sol(mesh.mids);P=np.exp(lp);rho=(P/K)**.75;mu=np.array([1/(2*c.X+.75*c.Y+.5*c.Z) for c in mesh.comp]);T=mesh.Tout*(P/mesh.Pout)**.25*mu/mu[-1]
    return np.log10(rho),np.log10(T),dict(nodes=len(poly.x),maximum_collocation_residual=float(max(poly.rms_residuals)),n=3,density_guess_factor=8)


class BVP:
    def __init__(self,mesh,eos,opacity,eliminated):
        self.mesh=mesh;self.eos=eos;self.op=opacity;self.eliminated=eliminated;self.N=len(mesh.rows);self.n=self.N-int(eliminated)
        _,_,rhoout,_=eos.invert(mesh.Pout,mesh.Tout,mesh.comp[-1]);self.lrout=math.log10(rhoout);self.ltout=math.log10(mesh.Tout)
        self.cache=[OrderedDict() for _ in range(self.N)]

    def pack(self,lr,lt):
        f,t=encode(lr,lt);return np.r_[f[:self.n],t[:self.n]]

    def unpack(self,y):
        lr,lt=decode(y[:self.n],y[self.n:])
        if self.eliminated:lr=np.r_[lr,self.lrout];lt=np.r_[lt,self.ltout]
        return lr,lt

    def state(self,y):
        mesh=self.mesh;lr,lt=self.unpack(y);rho=10**lr;T=10**lt;P=[];ad=[];K=[]
        for i,(a,b,c) in enumerate(zip(lr,lt,mesh.comp)):
            key=(float(a),float(b));cache=self.cache[i]
            if key not in cache:
                pressure,grad,_,_=self.eos.calc(float(a),float(b),c);kap=self.op.eval(float(a),float(b),c.X,float(mesh.rows[i]["zbar"]));cache[key]=(pressure,grad,kap)
                if len(cache)>8:cache.popitem(last=False)
            else:cache.move_to_end(key)
            pressure,grad,kap=cache[key];P.append(pressure);ad.append(grad);K.append(kap)
        P=np.array(P);ad=np.array(ad);K=np.array(K);ri,rf,rm=mesh.geometry(rho)
        return rho,T,P,ad,K,ri,rf,rm

    def residual(self,y):
        rho,T,P,ad,K,ri,rf,rm=self.state(y)
        return self.mesh.residual(P,T,K,ad,rf,self.eliminated)

    def solve(self,seed):
        y=self.pack(*seed);initial=self.residual(y)
        lo=np.r_[np.full(self.n,EPS),np.full(self.n,6.5+EPS)];hi=np.r_[np.full(self.n,1-EPS),np.full(self.n,7.3-EPS)]
        sol=least_squares(self.residual,y,bounds=(lo,hi),diff_step=DIFF_STEP,xtol=SOLVER_TOL,ftol=SOLVER_TOL,gtol=SOLVER_TOL,max_nfev=EVALUATION_CAP)
        r=self.residual(sol.x);state=self.state(sol.x);f=sol.x[:self.n];t=sol.x[self.n:]
        margin=min(float(f.min()),float(1-f.max()),float(t.min()-6.5),float(7.3-t.max()))
        result=dict(solver_success=bool(sol.success),message=sol.message,nfev=int(sol.nfev),initial_maximum=maxabs(initial),maximum=maxabs(r),rms=float(np.sqrt(np.mean(r*r))),
                    source_parameter_margin=margin,outer_boundary_relative=[float(state[2][-1]/self.mesh.Pout-1),float(state[1][-1]/self.mesh.Tout-1)])
        result["qualified"]=bool(sol.success and result["maximum"]<=RESIDUAL_TOL and margin>1e-7 and maxabs(result["outer_boundary_relative"])<=RESIDUAL_TOL)
        return result,state


def independent_audit(mesh,ref,opacity,state):
    rho,T,P,ad,K,ri,rf,rm=state;direct=[];directK=[];directad=[]
    for i,(d,t,c) in enumerate(zip(rho,T,mesh.comp)):
        v=ref.evaluate(float(d),float(t),c);direct.append(v.pressure_cgs);directad.append(v.nabla_ad)
        directK.append(opacity.independent(math.log10(d),math.log10(t),c.X,float(mesh.rows[i]["zbar"])))
    Q=np.array(direct);D=np.array(directad);O=np.array(directK)
    # Independent source package and opposite-axis opacity routes. Evaluate
    # face equations as ratios rather than the optimizer's normalized difference.
    w=mesh.w;Pf=w*Q[:-1]+(1-w)*Q[1:];Tf=w*T[:-1]+(1-w)*T[1:];kf=w*O[:-1]+(1-w)*O[1:]
    hydro=-G*mesh.faces[:-1]*mesh.mass*mesh.dmm/(4*math.pi*rf[:-1]**4)
    grad=3*kf*mesh.Lface[:-1]*Pf/(16*math.pi*CRAD*C*G*mesh.faces[:-1]*mesh.mass*Tf**4)
    adf=w*D[:-1]+(1-w)*D[1:];temp=grad*hydro/Pf
    h=maxabs(np.diff(Q)/hydro-1);tr=maxabs((np.diff(T)/Tf)/temp-1)
    volume=4*math.pi/3*(rf**3-ri**3);mass=maxabs(mesh.dm/(rho*volume)-1)
    expected=np.array([mesh.L0+math.fsum(mesh.dm[:i+1]*mesh.heat[:i+1]) for i in range(len(rho))]);heat=maxabs(mesh.Lface/expected-1)
    out=dict(public_eos_pressure_relative=maxabs(P/Q-1),public_eos_nabla_relative=maxabs(ad/D-1),independent_opacity_relative=maxabs(K/O-1),
             hydrostatic_relative=h,radiative_relative=tr,outer_pressure_relative=float(Q[-1]/mesh.Pout-1),outer_temperature_relative=float(T[-1]/mesh.Tout-1),
             shell_mass_relative=mass,prescribed_heat_relative=heat,minimum_radiative_margin=float(min(adf-grad)),
             density_log_range=[float(min(np.log10(rho))),float(max(np.log10(rho)))],
             temperature_log_range=[float(min(np.log10(T))),float(max(np.log10(T)))],
             opacity_logR_range=[float(min(np.log10(rho)-3*np.log10(T)+18)),float(max(np.log10(rho)-3*np.log10(T)+18))])
    parity=max(out["public_eos_pressure_relative"],out["public_eos_nabla_relative"],out["independent_opacity_relative"])
    if (not np.isfinite(list((h,tr,mass,heat,parity,*out["density_log_range"],*out["temperature_log_range"],*out["opacity_logR_range"]))).all()
            or max(h,tr,abs(out["outer_pressure_relative"]),abs(out["outer_temperature_relative"]))>RESIDUAL_TOL
            or np.any(grad<=0) or min(adf-grad)<=0 or max(mass,heat,parity)>1e-8):
        raise ValueError("independent finite-volume source audit failed")
    return out


def comparisons(mesh,state):
    p=mesh.original;rho,T,P,ad,K,ri,rf,rm=state;c=mesh.centers;f=mesh.complete
    # Outer rho/P/T/opacity derived from given P/T and composition, not an independent interior comparison.
    return dict(density=maxabs(rho[c[:-1]]/10**p.rows["logRho"][:-1]-1),temperature=maxabs(T[c[:-1]]/p.rows["temperature"][:-1]-1),
                pressure=maxabs(P[c[:-1]]/p.rows["pressure"][:-1]-1),opacity=maxabs(K[c[:-1]]/p.rows["opacity"][:-1]-1),
                midpoint_radius=maxabs(rm[c]/p.rm-1),face_radius=maxabs(rf[f]/p.rf[:len(f)]-1),
                midpoint_luminosity=maxabs(mesh.Lmid[c]/p.lm-1),face_luminosity=maxabs(mesh.Lface[f]/p.lf[:len(f)]-1))


def verify(new,old,profile,driver,opal_driver,raw,grid,report):
    verify_versions(new,old)
    for f,h in {**SOURCE_PINS,**OLD_AUDIT_PINS}.items():authenticate(old/f,h)
    p=Profile(profile);p.audit();ref,repeat=source_grid(new,driver,p,grid);e=SourceEOS(ref);o=SourceOpacity(old,opal_driver,raw);mesh=Mesh(p)
    independent=polytrope_seed(mesh,e);archive=(p.rows["logRho"].copy(),p.rows["logT"].copy())
    results=[];qualified={}
    for eliminated in (False,True):
        for name,seed in (("independent_n3",independent[:2]),("archived_numerical_initialization",archive)):
            label=("exact_outer_" if eliminated else "soft_outer_")+name
            try:
                bvp=BVP(mesh,e,o,eliminated);res,state=bvp.solve(seed)
                res.update(name=label,eliminated=eliminated,independent_seed=name=="independent_n3")
                if res["qualified"]:
                    res["independent_audit"]=independent_audit(mesh,ref,o,state);res["noninput_profile_relative"]=comparisons(mesh,state);qualified[label]=state
                results.append(res)
            except ValueError as exc:results.append(dict(name=label,qualified=False,rejection=str(exc),independent_seed=name=="independent_n3",eliminated=eliminated))
    # Fixed precedence, never rank by archived agreement.
    chosen=next((n for n in ("exact_outer_independent_n3","exact_outer_archived_numerical_initialization","soft_outer_independent_n3","soft_outer_archived_numerical_initialization") if n in qualified),None)
    fine=None
    if chosen is not None:
        coarse=qualified[chosen];refined=Mesh(p,True)
        if len(refined.rows)!=548 or len(refined.centers)!=183 or len(refined.complete)!=182:raise ValueError("unexpected refined mesh")
        seed=(np.interp(refined.mids,p.mids,np.log10(coarse[0])),np.interp(refined.mids,p.mids,np.log10(coarse[1])))
        try:
            bvp=BVP(refined,e,o,True);res,state=bvp.solve(seed);res.update(seed_from=chosen,cells=len(refined.rows),matched_centers=len(refined.centers),matched_faces=len(refined.complete))
            if res["qualified"]:
                res["independent_audit"]=independent_audit(refined,ref,o,state);res["noninput_profile_relative"]=comparisons(refined,state)
                c=refined.centers;f=refined.complete
                res["mesh_relative"]=dict(density=maxabs(state[0][c[:-1]]/coarse[0][:-1]-1),temperature=maxabs(state[1][c[:-1]]/coarse[1][:-1]-1),
                                           pressure=maxabs(state[2][c[:-1]]/coarse[2][:-1]-1),opacity=maxabs(state[4][c[:-1]]/coarse[4][:-1]-1),
                                           midpoint_radius=maxabs(state[7][c]/coarse[7]-1),face_radius=maxabs(state[6][f]/coarse[6][:-1]-1),
                                           midpoint_luminosity=maxabs(refined.Lmid[c]/mesh.Lmid-1),face_luminosity=maxabs(refined.Lface[f]/mesh.Lface[:-1]-1))
            fine=res
        except ValueError as exc:fine=dict(seed_from=chosen,qualified=False,rejection=str(exc))
    out=dict(scope="archived-boundary fixed finite-volume radiative core; separate independent and archived initializations, not forward evolution",
             profile_sha256=PROFILE_SHA,zones_sha256=ZONES_SHA,source_grid_sha256=GRID_SHA,source_grid_repeat=repeat,old_commit=OLD_COMMIT,
             boundary=dict(inner_face_radius=mesh.r0,inner_face_luminosity=mesh.L0,outer_midpoint_temperature=mesh.Tout,outer_midpoint_pressure=mesh.Pout),
             independent_seed=independent[2],residual_tolerance=RESIDUAL_TOL,solver_tolerance=SOLVER_TOL,evaluation_cap=EVALUATION_CAP,
             solves=results,mesh_refinement=fine)
    report.write_text(json.dumps(out,indent=2,sort_keys=True,allow_nan=False)+"\n")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    for n in ("new","old","profile","driver","opal_driver","raw","grid","report"):ap.add_argument("--"+n.replace("_","-"),dest=n,type=Path,required=True)
    a=ap.parse_args();verify(**vars(a))
