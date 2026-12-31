"""Conditional source-constrained static finite interior, not an evolved star."""
import argparse
from collections import OrderedDict
from dataclasses import dataclass
import json
import math
from pathlib import Path
import warnings
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve,MatrixRankWarning
from verify_mesa_builder_constraints import authenticate
from verify_mesa_core_profile import PROFILE_SHA
from verify_mesa_interior_cache import Cell,FastConductivity,ZONES,PLAN_SHA,DQ,DT,THIGH,valid_box,qp_to_rho,eos_point
from verify_mesa_local_eos_grid import local_spline
from verify_mesa_profile_opacity import local,RS,harmonic,SOURCE_PINS
from verify_mesa_steady_cox import cubic,cardano,G,C,CRAD,A0,ALPHA,THICK,CUBIC_GATE

CACHE_SHA='3e0e41bd7871511934a6657e8d81b619c2c241f9e888167da0eff8a395be4958'
PROOF_SHA='b6a63c736d4e70151dc095c796d14757cde4919072c482851d1154739c612f86'
RESID=1e-7;MESH_GATE=1e-3;SOURCE_GATE=1e-3;ARCHIVE_DIAGNOSTIC=.01
STEP=1e-6;MIN_STEP=1e-10;MAX_ITER=30;MAX_EVAL=500;MASS_GATE=1e-12


def cumsum_exact(values):
    vals=list(map(float,values));return np.asarray([math.fsum(vals[:i]) for i in range(1,len(vals)+1)])


def mid_volume_radius(logV):
    v=np.exp(logV);vi=np.r_[0.,v[:-1]];r=(3*v/(4*math.pi))**(1/3);rm=(3*(.5*(v+vi))/(4*math.pi))**(1/3);return v,r,rm


def volume_difference(logV):
    x=np.asarray(logV);v=np.exp(x)
    return np.r_[v[0],v[1:]*(-np.expm1(x[:-1]-x[1:]))]


class Mesh:
    def __init__(self,rows,msun,mstar,nsub):
        if nsub not in (1,3):raise ValueError('only frozen coarse/tripled mesh')
        self.nsub=nsub;self.rows={int(r['zone']):r for r in rows};self.ms=msun;self.mstar=mstar
        self.parent=[];self.dm=[];self.heating=[]
        for z in reversed(ZONES):
            r=self.rows[z];dm=mstar*10**float(r['logdq'])*(0.5 if z==24 else 1.);h=float(r['eps_nuc']-r['non_nuc_neu'])
            if dm<=0 or not math.isfinite(h):raise ValueError('invalid fixed source width/heating')
            self.parent.extend([z]*nsub);self.dm.extend([dm/nsub]*nsub);self.heating.extend([h]*nsub)
        self.parent=np.asarray(self.parent);self.dm=np.asarray(self.dm);self.heating=np.asarray(self.heating);self.N=len(self.dm);self.m=cumsum_exact(self.dm);self.mmid=self.m-.5*self.dm;self.L=cumsum_exact(self.dm*self.heating)
        if np.any(self.L<=0) or np.any(np.diff(self.m)<=0):raise ValueError('source heating/geometry cannot supply positive static luminosity')
        self.mout=float(self.m[-1]);self.recorded_boundary_mass=float(self.rows[24]['mmid'])*self.ms
        self.boundary_mass_relative=self.mout/self.recorded_boundary_mass-1
        if abs(self.boundary_mass_relative)>MASS_GATE:raise ValueError('stable half-cell mass boundary disagrees with archive representation')
        self.Pout=float(self.rows[24]['pressure']);self.Tout=float(self.rows[24]['temperature']);self.common_centers=np.arange(nsub//2,self.N,nsub);self.common_faces=np.arange(nsub-1,self.N,nsub)
        self.w=self.dm[1:]/(self.dm[:-1]+self.dm[1:]);self.dmm=np.r_[.5*(self.dm[:-1]+self.dm[1:]),.5*self.dm[-1]]


def regular_lane_emden():
    n=1.5;x0=1e-6
    def series(x):return np.array([1-x*x/6+n*x**4/120,x**3/3-n*x**5/30])
    def rhs(x,y):return [-y[1]/x**2,x*x*math.copysign(abs(y[0])**n,y[0])]
    def surface(x,y):return y[0]
    surface.terminal=True;surface.direction=-1
    sol=solve_ivp(rhs,(x0,10.),series(x0),method='DOP853',rtol=1e-12,atol=1e-14,max_step=.1,events=surface,dense_output=True)
    if not sol.success or not len(sol.t_events[0]):raise ValueError('independent polytrope surface unavailable')
    end=float(sol.t_events[0][0]);mu=float(sol.y_events[0][0][1])
    # Separate numerical center treatment vs existing verified M1 routine.
    from stel_evo.polytropes import solve
    ref=solve(n,rtol=1e-11,center=1e-4,points=401)
    if ref.status!='surface' or max(abs(end/ref.xi[-1]-1),abs(mu/ref.mu[-1]-1))>1e-8:raise ValueError('independent Lane-Emden reference mismatch')
    def value(x):return series(x) if x<x0 else sol.sol(x)
    return end,mu,value,dict(xi_surface=end,mu_surface=mu,reference_xi=float(ref.xi[-1]),reference_mu=float(ref.mu[-1]))


def independent_polytrope(Pout,rhoout,boundary_mass,mids):
    end,mu,value,meta=regular_lane_emden();n=1.5;K=Pout/rhoout**(1+1/n)
    def cutoff(logratio):
        rho=rhoout*math.exp(logratio);th=math.exp(-logratio/n);xi=brentq(lambda x:float(value(x)[0])-th,0.,end,xtol=1e-12,rtol=1e-12);a=math.sqrt((n+1)*K*rho**(1/n-1)/(4*math.pi*G));scale=4*math.pi*a**3*rho;return scale*float(value(xi)[1]),rho,xi,scale
    lo=math.log1p(1e-8);hi=math.log(1e12)
    if not cutoff(lo)[0]<boundary_mass<cutoff(hi)[0]:raise ValueError('independent polytrope mass outside predeclared density bracket')
    ratio=brentq(lambda x:cutoff(x)[0]/boundary_mass-1,lo,hi,xtol=1e-11,rtol=1e-11);mass,rhoc,cut,scale=cutoff(ratio)
    rho=[]
    for m in mids:
        x=brentq(lambda u:float(value(u)[1])-m/scale,0.,cut,xtol=1e-12,rtol=1e-12);rho.append(rhoc*float(value(x)[0])**n)
    rho=np.asarray(rho);meta.update(K=K,rho_c=rhoc,cutoff_xi=cut,boundary_mass_relative=mass/boundary_mass-1,density_ratio=math.exp(ratio));return rho,K*rho**(1+1/n),meta


def finite_positive(qs):return all(math.isfinite(float(x)) and float(x)>0 for x in qs)


def source_at(cell,q,t):
    e,ident,k,_,_=cell.eval(q,t)
    if max(ident.values())>SOURCE_GATE or not finite_positive([e[j] for j in ('pressure','cv','cp','grada','chi_rho','chi_t')]+[k['effective']]):raise ValueError('candidate source thermodynamic/opacity domain gate failed')
    return dict(q=q,t=t,rho=10**qp_to_rho(q,t),T=10**t,P=e['pressure'],cv=e['cv'],cp=e['cp'],ct=e['chi_t'],cr=e['chi_rho'],ad=e['grada'],k=k['effective'],identity=max(ident.values()))


def fixed_boundary(cell,P,T):
    q0=cell.case['q0'];t=math.log10(T);lo=q0-DQ+1e-10;hi=q0+DQ-1e-10
    def f(q):return math.log(source_at(cell,q,t)['P']/P)
    if not f(lo)<0<f(hi):raise ValueError('outer fixed P/T outside frozen source inverse bracket')
    q=brentq(f,lo,hi,xtol=1e-13,rtol=1e-13);s=source_at(cell,q,t)
    if max(abs(s['P']/P-1),abs(s['T']/T-1))>1e-10:raise ValueError('outer P/T source inversion fails')
    return s


def source_temperature_at_density(cell,rho,P):
    c=cell.case;lr=math.log10(rho);lo=max(c['t0']-DT,THIGH,(lr+12-(c['q0']+DQ))/2)+1e-10;hi=min(c['t0']+DT,(lr+12-(c['q0']-DQ))/2)-1e-10
    if hi<=lo:raise ValueError('independent seed density outside fixed source q/T box')
    def f(t):return math.log(source_at(cell,lr-2*t+12,t)['P']/P)
    if not f(lo)<0<f(hi):raise ValueError('independent seed polytropic pressure outside fixed source inversion bracket')
    t=brentq(f,lo,hi,xtol=1e-12,rtol=1e-12);q=lr-2*t+12;return q,t


def blend_faces(s,w,boundary):
    return {k:np.r_[w*s[k][:-1]+(1-w)*s[k][1:],boundary[k]] for k in ('P','T','rho','cp','ct','cr','ad','k')}


def gradients(face,m,r,L,independent=False):
    P,T,rho,cp,ct,cr,ad,k=(face[n] for n in ('P','T','rho','cp','ct','cr','ad','k'));g=G*m/r**2;pr=CRAD*T**4/3
    gradr=P*k*L/(16*math.pi*C*G*m*pr) if independent else 3*k*L*P/(16*math.pi*CRAD*C*G*m*T**4)
    if not all(np.isfinite(gradr)) or np.any(gradr<=0) or np.any(ad<=0):raise ValueError('invalid finite interior gradients')
    grad=gradr.copy();zeta=np.zeros_like(gradr);flux_rad=np.ones_like(gradr);maxroot=0.;tau=np.full_like(gradr,np.nan)
    for i in np.flatnonzero(gradr>ad):
        lam=ALPHA*min(P[i]/(g[i]*rho[i]),math.sqrt(P[i]/G)/rho[i]);tau[i]=k[i]*rho[i]*lam
        if tau[i]<THICK:raise ValueError(f'candidate unstable thin face {i}: tau={tau[i]:.17g}')
        Q=ct[i]/cr[i];kc=cp[i]*g[i]*lam**2*rho[i]*math.sqrt(Q*rho[i]/(2*P[i]))/9;kr=4/3*CRAD*C*T[i]**3/(k[i]*rho[i]);A=kc/kr;s=gradr[i]-ad[i];delta=A*A*s
        if independent:
            gamma=cardano(delta);scaled=abs((gamma/delta)*(1+gamma*(1+A0*gamma))-1)
        else:gamma,scaled=cubic(delta)
        maxroot=max(maxroot,scaled)
        if scaled>CUBIC_GATE:raise ValueError('stable Cox source cubic fails')
        c1=gamma/delta;c2=c1*gamma;zeta[i]=A0*c2*gamma;grad[i]=ad[i]+s*(c1+c2)
        flux_rad[i]=grad[i]/gradr[i]
    flux_conv=np.where(gradr>ad,zeta*(gradr-ad)/gradr,0.);closure=float(np.max(abs(flux_rad+flux_conv-1)))
    if closure>1e-10 or min(flux_rad)<0 or min(flux_conv)<0:raise ValueError('conditional flux partition fails')
    return dict(grad=grad,gradr=gradr,flux_rad=flux_rad,flux_conv=flux_conv,unstable=gradr>ad,tau=tau,maxroot=maxroot,flux_closure=closure)


def physical_residual(mesh,state,boundary,logV,independent=False):
    V,r,rm=mid_volume_radius(logV);s=state
    if not np.isfinite(V).all() or np.any(V<=0) or np.any(np.diff(V)<=0) or np.any(np.diff(np.r_[s['P'],boundary['P']])>=0) or np.any(np.diff(np.r_[s['T'],boundary['T']])>=0):raise ValueError('nonmonotone physical volume, pressure or temperature')
    dv=np.r_[V[0],np.diff(V)] if independent else volume_difference(logV);target=mesh.dm/s['rho'];rv=(dv-target)/target
    faces=blend_faces(s,mesh.w,boundary);gr=gradients(faces,mesh.m,r,mesh.L,independent=independent)
    hyd=-G*mesh.m*mesh.dmm/(4*math.pi*r**4);th=gr['grad']*hyd/faces['P'];hp=np.diff(np.r_[s['P'],boundary['P']]);tp=np.diff(np.r_[s['T'],boundary['T']])/faces['T'];rh=(hp-hyd)/abs(hyd);rt=(tp-th)/abs(th)
    res=np.r_[rv,rh,rt]
    if not np.isfinite(res).all():raise ValueError('nonfinite physical residual')
    return res,dict(V=V,rface=r,rmid=rm,**gr)


def masks(N,col):
    field,i=divmod(col,N)
    if field<2:return [i]+[N+j for j in (i-1,i) if 0<=j<N]+[2*N+j for j in (i-1,i) if 0<=j<N]
    return [j for j in (i,i+1) if j<N]+[N+i,2*N+i]


def colored_jacobian(fun,y,h,N):
    rr=[];cc=[];vv=[]
    for f in range(3):
        for parity in range(2):
            ids=np.arange(f*N+parity,(f+1)*N,2);plus=y.copy();minus=y.copy();plus[ids]+=h[ids];minus[ids]-=h[ids];fp=fun(plus);fm=fun(minus);df=fp-fm
            for i in ids:
                rows=masks(N,int(i));rr.extend(rows);cc.extend([int(i)]*len(rows));vv.extend(df[rows]/(2*h[i]))
    return coo_matrix((vv,(rr,cc)),shape=(3*N,3*N)).tocsc()


class Solver:
    def __init__(self,mesh,cells,boundary):self.mesh=mesh;self.cells=cells;self.boundary=boundary;self.eval_count=0;self.cache=[OrderedDict() for _ in range(mesh.N)]
    def states(self,y):
        N=self.mesh.N;q,t=y[:N],y[N:2*N];ans=[]
        for i,(z,qi,ti) in enumerate(zip(self.mesh.parent,q,t)):
            key=(float(qi),float(ti));d=self.cache[i]
            if key not in d:
                try:d[key]=source_at(self.cells[int(z)],*key)
                except (ValueError,OverflowError,FloatingPointError) as exc:raise ValueError(f'zone {z} cell {i} q={qi:.17g} t={ti:.17g}: {exc}') from exc
                if len(d)>12:d.popitem(last=False)
            else:d.move_to_end(key)
            ans.append(d[key])
        return {k:np.asarray([r[k] for r in ans]) for k in ans[0]}
    def evaluate(self,y):
        self.eval_count+=1
        if self.eval_count>MAX_EVAL:raise RuntimeError('frozen residual evaluation cap exceeded')
        if not np.isfinite(y).all():raise ValueError('nonfinite Newton state')
        return physical_residual(self.mesh,self.states(y),self.boundary,y[2*self.mesh.N:])[0]
    def steps(self,y):
        N=self.mesh.N;h=np.full(3*N,STEP);v=np.exp(y[2*N:]);q=y[:N];t=y[N:2*N]
        for i,z in enumerate(self.mesh.parent):
            c=self.cells[int(z)].case
            h[i]=min(STEP,.1*(DQ-abs(q[i]-c['q0'])));h[N+i]=min(STEP,.1*(DT-abs(t[i]-c['t0'])),.1*(t[i]-THIGH))
            low=(v[i]-(v[i-1] if i else 0.))/v[i];up=(v[i+1]-v[i])/v[i] if i+1<N else 1.
            h[2*N+i]=min(STEP,.01*min(low,up))
        if np.any(h<MIN_STEP):raise ValueError('source/geometry centered-difference margin below frozen floor')
        return h
    def solve(self,y):
        history=[];failed=[];status='unqualified';reason=None;res=None
        try:
            res=self.evaluate(y);history.append(dict(iteration=0,max_residual=float(max(abs(res))),L2=float(np.linalg.norm(res)),evaluations=self.eval_count));print('Newton initial',self.mesh.N,history[-1],flush=True)
            for i in range(1,MAX_ITER+1):
                if max(abs(res))<=RESID:status='residual converged';break
                J=colored_jacobian(self.evaluate,y,self.steps(y),self.mesh.N)
                with warnings.catch_warnings():
                    warnings.simplefilter('error',MatrixRankWarning);d=spsolve(J,-res)
                if not np.isfinite(d).all():raise ValueError('nonfinite sparse Newton step')
                norm=np.linalg.norm(res);accepted=False
                for p in range(11):
                    alpha=2.**(-p);trial=y+alpha*d
                    try:r=self.evaluate(trial)
                    except (ValueError,OverflowError,FloatingPointError) as exc:failed.append(dict(iteration=i,alpha=alpha,reason=str(exc)));continue
                    if np.linalg.norm(r)<=(1-1e-4*alpha)*norm:
                        y=trial;res=r;accepted=True;history.append(dict(iteration=i,alpha=alpha,max_residual=float(max(abs(res))),L2=float(np.linalg.norm(res)),evaluations=self.eval_count));print('Newton accepted',self.mesh.N,history[-1],flush=True);break
                    failed.append(dict(iteration=i,alpha=alpha,reason='physical residual L2 did not meet Armijo'))
                if not accepted:raise ValueError('frozen physical line search rejected every step')
            if res is not None and max(abs(res))<=RESID:status='residual converged'
            if status!='residual converged':reason='frozen accepted-iteration cap'
        except (ValueError,RuntimeError,OverflowError,FloatingPointError,MatrixRankWarning) as exc:reason=str(exc)
        return dict(status=status,reason=reason,history=history,rejected_trials=failed,evaluations=self.eval_count,qualified=bool(status=='residual converged' and reason is None)),y


def seed_y(q,t,mesh):
    q=np.asarray(q);t=np.asarray(t);rho=10**(q+2*t-12);return np.r_[q,t,np.log(cumsum_exact(mesh.dm/rho))]


def independent_seed(mesh,cells,boundary):
    rho,P,meta=independent_polytrope(mesh.Pout,boundary['rho'],mesh.mout,mesh.mmid);q=[];t=[];fail=[]
    for i,(z,r,p) in enumerate(zip(mesh.parent,rho,P)):
        try:qi,ti=source_temperature_at_density(cells[int(z)],float(r),float(p));q.append(qi);t.append(ti)
        except (ValueError,OverflowError,FloatingPointError) as exc:fail.append(dict(cell=i,zone=int(z),rho=float(r),P=float(p),reason=str(exc)))
    return (None if fail else seed_y(q,t,mesh)),dict(polytrope=meta,seed_source_rejections=fail,qualified=not fail)


def archive_seed(mesh,cells,boundary):
    if mesh.nsub!=1:raise ValueError('archive seed only on coarse mesh')
    q=np.asarray([cells[int(z)].case['q0'] for z in mesh.parent]);t=np.asarray([cells[int(z)].case['t0'] for z in mesh.parent]);w=(mesh.mmid[-1]-mesh.mmid[-2])/(mesh.mout-mesh.mmid[-2]);q[-1]=(1-w)*q[-2]+w*boundary['q'];t[-1]=(1-w)*t[-2]+w*boundary['t']
    return seed_y(q,t,mesh)


def refined_seed(coarse,y,fine,boundary):
    n=coarse.N;x=np.r_[coarse.mmid,coarse.mout]**(2/3);xf=fine.mmid**(2/3);arr=[]
    for v,last in ((y[:n],boundary['q']),(y[n:2*n],boundary['t'])):
        vals=np.r_[v,last];w=np.interp(xf,x,vals);mask=xf<x[0];w[mask]=vals[0]+(vals[1]-vals[0])*(xf[mask]-x[0])/(x[1]-x[0]);arr.append(w)
    return seed_y(*arr,fine)


def independent_state(cell,q,t):
    # Independent opposite-order local spline and original clamped conductivity.
    a=cell.audit(q,t)
    if not a['qualified']:raise ValueError('final independent source offgrid/padding parity fails')
    c=cell.case;qi,ti=c['stencils']['e6'];v,dq,dt,_,_=local_spline(q,t,qi,ti,cell.arrays['e6']);e,ident=eos_point(v,dq,dt,q,t);rho=qp_to_rho(q,t);R=q-t+6;ri,ti=c['stencils']['k8'];val,dr,dc,_,_=local(RS[list(ri)],cell.ts[list(ti)],cell.arrays['k8'],R,t);cr=cell.cond.ref.evaluate_outer(rho,t,c['zbar']);rad=10**float(val);k=1/(1/rad+1/cr['cond']);return dict(q=q,t=t,rho=10**rho,T=10**t,P=e['pressure'],cv=e['cv'],cp=e['cp'],ct=e['chi_t'],cr=e['chi_rho'],ad=e['grada'],k=k,identity=max(ident.values()))


def final_audit(solver,y):
    m=solver.mesh;N=m.N;state=solver.states(y);res,geo=physical_residual(m,state,solver.boundary,y[2*N:]);ind=[independent_state(solver.cells[int(z)],float(q),float(t)) for z,q,t in zip(m.parent,y[:N],y[N:2*N])];I={k:np.asarray([r[k] for r in ind]) for k in ind[0]};b=independent_state(solver.cells[24],solver.boundary['q'],solver.boundary['t']);rr,gg=physical_residual(m,I,b,y[2*N:],independent=True)
    meta=dict(original_max_residual=float(max(abs(res))),independent_max_residual=float(max(abs(rr))),independent_residual_parity=float(max(abs(rr-res))),boundary_P_relative=b['P']/m.Pout-1,boundary_T_relative=b['T']/m.Tout-1,energy_source_sum=math.fsum(m.dm*m.heating),outer_L=float(m.L[-1]),mass_sum=math.fsum(m.dm),outer_m=m.mout,archived_boundary_mass=m.recorded_boundary_mass,boundary_mass_relative=m.boundary_mass_relative,source_cubic_max=geo['maxroot'],independent_cubic_max=gg['maxroot'],source_flux_closure=geo['flux_closure'],independent_flux_closure=gg['flux_closure'],source_thermodynamic_max=float(max(state['identity'])),source_independent_field_parity=max(float(np.max(abs(state[k]/I[k]-1))) for k in ('P','T','rho','cp','ct','cr','ad','k')))
    meta['qualified']=bool(max(meta['original_max_residual'],meta['independent_max_residual'],meta['independent_residual_parity'],meta['source_independent_field_parity'])<=RESID and max(abs(meta['boundary_P_relative']),abs(meta['boundary_T_relative']),abs(meta['energy_source_sum']/meta['outer_L']-1),abs(meta['mass_sum']/meta['outer_m']-1),abs(m.boundary_mass_relative))<=MASS_GATE)
    archive=[]
    for i,j in zip(m.common_centers,m.common_faces):
        z=int(m.parent[i]);r=m.rows[z]
        if z==24:continue
        vals=dict(P=state['P'][i]/float(r['pressure'])-1,T=state['T'][i]/float(r['temperature'])-1,rho=state['rho'][i]/10**float(r['logRho'])-1,rface=geo['rface'][j]/float(r['radius_cm'])-1,L=m.L[j]/float(r['lum_erg_s'])-1)
        archive.append(dict(zone=z,signed_relative={k:float(v) for k,v in vals.items()}))
    meta['archive_proximity_max']=max(abs(v) for r in archive for v in r['signed_relative'].values());meta['archive_1pct_diagnostic']=meta['archive_proximity_max']<=ARCHIVE_DIAGNOSTIC
    common=dict(P=state['P'][m.common_centers],T=state['T'][m.common_centers],rho=state['rho'][m.common_centers],rface=geo['rface'][m.common_faces],L=m.L[m.common_faces])
    return meta,dict(common={k:v.tolist() for k,v in common.items()},archive=archive,q=y[:N].tolist(),t=y[N:2*N].tolist(),logV=y[2*N:].tolist(),rface=geo['rface'].tolist(),m=m.m.tolist(),L=m.L.tolist(),grad=geo['grad'].tolist(),flux_rad=geo['flux_rad'].tolist(),flux_conv=geo['flux_conv'].tolist())


def solve_one(mesh,cells,boundary,seed):
    solver=Solver(mesh,cells,boundary);result,y=solver.solve(seed)
    if result['qualified']:
        print('independent final audit',mesh.N,flush=True)
        try:audit,data=final_audit(solver,y);result.update(independent=audit,state=data,qualified=bool(audit['qualified']))
        except (ValueError,OverflowError,FloatingPointError) as exc:result.update(independent_rejection=str(exc),qualified=False)
    return result,y


def verify(old,profile,cachefile,proof,report):
    p=json.loads(authenticate(proof,PROOF_SHA).read_text());c=json.loads(authenticate(cachefile,CACHE_SHA).read_text())
    if not p['qualified'] or p['cache_sha256']!=CACHE_SHA or p['plan_sha256']!=PLAN_SHA or p['qualified_zones']!=754 or p['qualified_probes']!=6781 or c['plan_sha256']!=PLAN_SHA or c['zones']!=list(ZONES):raise ValueError('reviewed source-only cache proof required')
    cond=FastConductivity(old/'kap/preprocessor/condtabl.d');cells={r['case']['zone']:Cell(r['case'],r['arrays'],c['opacity_t_axis'],cond) for r in c['cells']}
    if set(cells)!=set(ZONES):raise ValueError('reviewed source cache zone coverage unavailable')
    p=authenticate(profile,PROFILE_SHA);lines=p.read_text().splitlines();header=dict(zip(lines[1].split(),lines[2].split()));rows=np.genfromtxt(p,names=True,skip_header=5);ms=float(header['msun']);mstar=float(header['star_mass'])*ms
    mesh=Mesh(rows,ms,mstar,1);bc=fixed_boundary(cells[24],mesh.Pout,mesh.Tout);out=dict(scope='conditional static finite interior prescribed composition/heating; no photosphere or historical MESA evolution',cache_sha256=CACHE_SHA,cache_proof_sha256=PROOF_SHA,boundary=bc,boundary_mass=mesh.mout,archived_boundary_mass=mesh.recorded_boundary_mass,outer_mass_relative=mesh.boundary_mass_relative,coarse_cells=mesh.N,coarse_mass_widths=mesh.dm.tolist(),heating_integrated=float(mesh.L[-1]),controls=dict(max_iterations=MAX_ITER,max_residual_evals=MAX_EVAL,residual=RESID,mesh=MESH_GATE,source=SOURCE_GATE,archive_diagnostic=ARCHIVE_DIAGNOSTIC),runs=[])
    progress=report.with_suffix('.progress.json')
    def checkpoint(stage):
        progress.write_text(json.dumps(dict(stage=stage,partial=out),indent=2,sort_keys=True,allow_nan=False)+'\n')
        print('checkpoint',stage,flush=True)
    for name in ('independent_n15','archive_numerical'):
        checkpoint(name+' seed')
        try:
            if name=='independent_n15':seed,sm=independent_seed(mesh,cells,bc)
            else:seed=archive_seed(mesh,cells,bc);sm=dict(qualified=True,scope='archive-centered numerical initialization only, last half-cell interpolated to boundary')
            if seed is None:out['runs'].append(dict(name=name,seed=sm,qualified=False));checkpoint(name+' rejected seed');continue
            r,y=solve_one(mesh,cells,bc,seed);entry=dict(name=name,seed=sm,coarse=r,qualified=False);out['runs'].append(entry);checkpoint(name+' coarse finished')
            if r['qualified']:
                try:
                    fine=Mesh(rows,ms,mstar,3)
                    if abs(fine.mout/mesh.mout-1)>MASS_GATE:raise ValueError('refined source boundary mass changed')
                    f,fy=solve_one(fine,cells,bc,refined_seed(mesh,y,fine,bc));entry['refined']=f
                    if f['qualified']:
                        d={k:float(np.max(abs(np.asarray(f['state']['common'][k])/np.asarray(r['state']['common'][k])-1))) for k in r['state']['common']};entry['mesh_relative']=d;entry['qualified']=max(d.values())<=MESH_GATE
                except (ValueError,RuntimeError,OverflowError,FloatingPointError) as exc:entry['refinement_rejection']=str(exc)
            checkpoint(name+' finished')
        except (ValueError,RuntimeError,OverflowError,FloatingPointError) as exc:out['runs'].append(dict(name=name,qualified=False,rejection=str(exc)));checkpoint(name+' rejected')
    out['independent_initialization_qualified']=next(x['qualified'] for x in out['runs'] if x['name']=='independent_n15');out['archive_initialization_qualified']=next(x['qualified'] for x in out['runs'] if x['name']=='archive_numerical');out['qualified']=out['independent_initialization_qualified'];report.write_text(json.dumps(out,indent=2,sort_keys=True,allow_nan=False)+'\n')

if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    for n in ('old','profile','cachefile','proof','report'):a.add_argument('--'+n.replace('_','-'),dest=n,type=Path,required=True)
    verify(**vars(a.parse_args()))
