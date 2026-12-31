"""Manufactured common-pressure equal-mass mixing + reduced pp-I control."""
import argparse
from hashlib import sha256
import json
import math
from pathlib import Path
import subprocess
import numpy as np
from scipy.integrate import solve_ivp,simpson
from stel_evo.hydrogen import Abundances,A,Z,SPECIES,MASS_EXCESS,MEV_PER_MOL,coefficients
from stel_evo.freeeos_mapping import FrozenFreeEosMixture
from verify_mesa_finite_core import Profile,ZONES_SHA
from verify_mesa_core_profile import PROFILE_SHA,PROBE_SHA,physical_abundance,verify_versions
from verify_mesa_builder_constraints import ARCHIVE_SHA256,MASS_SHA,authenticate
from verify_mesa_composition_energy import AUTHOR_PINS,native_states
from verify_native_mixed_pp import (ZONE,DURATION,NATIVE_CAP,ABS_LEDGER,MASS_RELEASE_TOL,ENERGY_TOL,QUADRATURE_TOL,METHOD_TOL,PARSER_TOL,CV_TOL,
    P,D,H3,H4,RR,Q,NU,S,DATA,NativeEOS,hot_domain,bare_rates,fluxes,equilibrium_seed,relative,neutral_h2_offset)
from verify_native_mixed_pp_isobaric import (PressureEnthalpy,enthalpy,PRESSURE_H_TOL,INDEPENDENT_INVERSION_TOL,NEWTON_TOL,NEWTON_CAP,DAMPING,RHO_MARGIN_LN,INDEPENDENT_T_MARGIN)

DX=.0001
DLOGT=.001
MIX_FACTOR=1. # lambda * duration, predeclared manufactured exchange
Y_SCALE=1e-4
H_SCALE=1e12
RTOL=1e-9
ATOL=1e-11
ANALYTIC_REL=1e-7
ANALYTIC_INVERSION_REL=1e-8
QUAD_COUNTS=(65,129)
SOLVES=((False,'BDF',.125),(False,'Radau',.125),(True,'BDF',.25),(True,'BDF',.125),(True,'Radau',.125))
ACTIVE=(P,D,H3,H4)
FIXED=tuple(i for i in range(len(A)) if i not in ACTIVE)


def maxabs(a):return float(np.max(np.abs(a)))


def analytic_exchange(initial,t):
    """Equal masses, pure antisymmetric exchange, exact mean/difference law."""
    a,b=np.asarray(initial,dtype=float);mean=(a+b)/2;half=(a-b)/2*math.exp(-2*MIX_FACTOR*t)
    return np.asarray([mean+half,mean-half])


def mixed_initial(base,temp,sign):
    if sign not in (-1,1):raise ValueError('two frozen initial signs required')
    X=np.asarray(base.X,dtype=float).copy();X[P]+=sign*DX;X[H4]-=sign*DX
    return equilibrium_seed(Abundances(tuple(X),base.spectators),temp*math.exp(sign*DLOGT))


class MeasuredNativeEOS(NativeEOS):
    """Counters only; exact underlying source and cache are unchanged."""
    def __init__(self,driver):
        super().__init__(driver);self.point_requests=0;self.exact_cache_hits=0
    def point(self,rho,temp,ab):
        self.point_requests+=1;before=self.calls
        value=super().point(rho,temp,ab)
        if self.calls==before:self.exact_cache_hits+=1
        return value


class TwoCell:
    def __init__(self,rho,temp,base,eos):
        self.eos=eos;self.rho0=rho;self.temp0=temp;self.inv=PressureEnthalpy(eos,rho,temp,equilibrium_seed(base,temp));self.p_ext=self.inv.p_ext
        self.ab0=[mixed_initial(base,temp,s) for s in (1,-1)];self.y0=np.asarray([a.Y for a in self.ab0]);self.t0=np.asarray([temp*math.exp(s*DLOGT) for s in (1,-1)])
        self.r0=[];self.points0=[];self.h0=[];self.e0=[];self.f0=[]
        for a,t in zip(self.ab0,self.t0):
            r,p=self.inv.invert_pressure(t,a);self.r0.append(r);self.points0.append(p);self.h0.append(enthalpy(p,self.p_ext,r));self.e0.append(p['energy']);self.f0.append(fluxes(r,bare_rates(t),a.Y))
        self.r0=np.asarray(self.r0);self.h0=np.asarray(self.h0);self.e0=np.asarray(self.e0);self.f0=np.asarray(self.f0);self.ext_scale=float(max(self.f0[:,0].max(),self.f0[:,2].max())*DURATION)
        if self.ext_scale<=0 or max(relative(f[0],f[1]) for f in self.f0)>1e-14:raise ValueError('two-cell initial D balance invalid')
        if abs(float(A@self.y0[0])-float(A@self.y0[1]))>ABS_LEDGER:raise ValueError('equal-cell active baryon inventories differ')
        self.max_newton=0;self.rhs_calls=0;self.maximum_rhs_trial_tau=0.;self.inversion_requests=0;self.pressure_seed=None
    def decode(self,state):
        s=np.asarray(state,dtype=float).reshape(2,7)
        if not np.isfinite(s).all():raise ValueError('nonfinite two-cell trial')
        ab=[];h=[];ext=[]
        for i,a in enumerate(self.ab0):
            y0=self.y0[i];yd=y0[D]*math.exp(s[i,0]);dy3=Y_SCALE*s[i,1];dy4=Y_SCALE*s[i,2];yp=y0[P]-2*(yd-y0[D])-3*dy3-4*dy4;y3=y0[H3]+dy3;y4=y0[H4]+dy4
            if min(yp,yd,y3,y4)<=0:raise ValueError('nonpositive two-cell isotope trial')
            X=np.asarray(a.X,dtype=float).copy();X[list(ACTIVE)]=A[list(ACTIVE)]*np.array([yp,yd,y3,y4]);ab.append(Abundances(tuple(X),a.spectators))
            h.append(self.h0[i]+H_SCALE*s[i,3]);ext.append(self.ext_scale*s[i,4:])
        return ab,np.asarray(h),np.asarray(ext)
    def thermal(self,state,burn):
        ab,h,ext=self.decode(state);s=np.asarray(state).reshape(2,7);rho=[];temp=[];points=[];ff=[]
        for i,(a,H) in enumerate(zip(ab,h)):
            if np.array_equal(s[i],np.zeros(7)):r,t,p=self.r0[i],self.t0[i],self.points0[i]
            else:
                self.inversion_requests+=1
                if self.pressure_seed is None:r,t,p,n,_=self.inv.solve(a,H)
                else:r,t,p,n,_=self.inv.solve(a,H,initial_logs=self.pressure_seed(i,s[i]))
                self.max_newton=max(self.max_newton,n)
            rho.append(r);temp.append(t);points.append(p);ff.append(fluxes(r,bare_rates(t),a.Y) if burn else np.zeros(3))
        y=np.asarray([a.Y for a in ab]);mix=(y[1]-y[0])*MIX_FACTOR;mh=float(h[1]-h[0])*MIX_FACTOR
        return dict(ab=ab,y=y,h=h,ext=ext,rho=np.asarray(rho),temp=np.asarray(temp),points=points,flux=np.asarray(ff),mix=np.asarray([mix,-mix]),mix_h=np.asarray([mh,-mh]))
    def rhs(self,t,state,burn):
        self.rhs_calls+=1;self.maximum_rhs_trial_tau=max(self.maximum_rhs_trial_tau,float(t))
        q=self.thermal(state,burn);s=np.asarray(state).reshape(2,7);result=[]
        for i in range(2):
            y=q['y'][i];f=q['flux'][i];m=q['mix'][i];mh=q['mix_h'][i]
            diff=0.
            if burn:
                rates=bare_rates(q['temp'][i]);eq=.5*(rates[0]/rates[1])*y[P]
                diff=-f[0]*math.expm1(s[i,0]-math.log(eq/self.y0[i,D]))
            result.append([DURATION*diff/y[D]+m[D]/y[D],(DURATION*(f[1]-2*f[2])+m[H3])/Y_SCALE,(DURATION*f[2]+m[H4])/Y_SCALE,
                           (DURATION*float((Q-NU)@f)+mh)/H_SCALE,*(DURATION*f/self.ext_scale)])
        a=np.asarray(result).ravel()
        if not np.isfinite(a).all():raise ValueError('nonfinite two-cell source RHS')
        return a
    def ledger(self,state,burn):
        q=self.thermal(state,burn);ab=q['ab'];y=q['y'];ext=q['ext'];points=q['points'];delta=y-self.y0
        if np.any(ext<0) or np.any(y<0):raise ValueError('negative accepted two-cell extent/abundance')
        if any(tuple(a.X[k] for k in FIXED)!=tuple(self.ab0[i].X[k] for k in FIXED) or a.spectators!=self.ab0[i].spectators for i,a in enumerate(ab)):raise ValueError('accepted fixed isotope inventory changed')
        baryon=max(abs(float(A@a.Y)+a.spectator_baryon_fraction-1.) for a in ab);charge=abs(sum(a.electron_fraction-b.electron_fraction for a,b in zip(ab,self.ab0))+sum(ext[:,0]))
        species=maxabs(np.sum(delta,axis=0)-S@np.sum(ext,axis=0));gross=ext@Q;nu=ext@NU;heat=gross-nu;rest=float(MASS_EXCESS@np.sum(self.y0-y,axis=0)*MEV_PER_MOL)
        e=np.asarray([p['energy'] for p in points]);dE=e-self.e0;work=self.p_ext*(1/q['rho']-1/self.r0);dH=q['h']-self.h0;physical_H=np.asarray([enthalpy(p,self.p_ext,r) for p,r in zip(points,q['rho'])]);P=np.asarray([p['pressure'] for p in points]);
        scale=max(abs(sum(heat)),float(sum(self.e0))*1e-6,1.);hscale=max(abs(sum(heat)),float(sum(self.h0))*1e-6,1.);rscale=max(abs(sum(gross)),float(sum(self.e0))*1e-6,1.)
        q.update(gross=gross,nu=nu,heat=heat,rest=rest,dE=dE,work=work,dH=dH,P=P,baryon=baryon,charge=charge,species=species,
                 global_energy_error=abs(sum(dE+work)-sum(heat))/scale,global_enthalpy_error=abs(sum(dH)-sum(heat))/hscale,global_rest_error=abs(rest-sum(gross))/rscale,
                 pressure_error=maxabs(P/self.p_ext-1),source_enthalpy_error=maxabs((physical_H-q['h'])/self.inv.h0))
        return q
    def quadrature(self,sol,count,burn):
        ts=np.linspace(0,1,count);f=[];m=[];h=[];press=[];v=[]
        for t in ts:
            q=self.thermal(sol.sol(t),burn);f.append(q['flux']);m.append(q['mix']);h.append(q['mix_h']);press.append([p['pressure'] for p in q['points']]);v.append(1/q['rho'])
        f=simpson(np.asarray(f),x=ts,axis=0)*DURATION;m=simpson(np.asarray(m),x=ts,axis=0);h=simpson(np.asarray(h),x=ts,axis=0);P=np.asarray(press);V=np.asarray(v);work=np.sum((P[:-1]+P[1:])/2*np.diff(V,axis=0),axis=0)
        return dict(flux=f,mix=m,mix_h=h,work=work)


def global_error_metrics(accepted):
    fields=('baryon','charge','species','global_energy_error','global_enthalpy_error','global_rest_error','pressure_error','source_enthalpy_error')
    return {k:max(q[k] for q in accepted) for k in fields}


def independent_cell_ledgers(zone,end,quadrature):
    delta=end['y']-zone.y0;ext=end['ext'];mix=quadrature['mix'];mix_h=quadrature['mix_h'];heat=end['heat']
    species=maxabs(delta-(S@ext.T).T-mix)
    charges=np.asarray([a.electron_fraction-b.electron_fraction for a,b in zip(end['ab'],zone.ab0)])
    charge=maxabs(charges+ext[:,0]-mix@Z)
    energy=[];enthalpy_err=[]
    for i in range(2):
        scale=max(abs(heat[i]),abs(mix_h[i]),abs(zone.e0[i])*1e-6,1.)
        energy.append(abs(end['dE'][i]+end['work'][i]-heat[i]-mix_h[i])/scale)
        enthalpy_err.append(abs(end['dH'][i]-heat[i]-mix_h[i])/scale)
    return dict(species_abs=species,charge_abs=charge,energy_relative=max(energy),enthalpy_relative=max(enthalpy_err),mix_species_antisym_abs=maxabs(np.sum(mix,axis=0)),mix_enthalpy_antisym_abs=abs(float(sum(mix_h))))


def array_relative(a,b):return max(relative(x,y) for x,y in zip(np.ravel(a),np.ravel(b)))


def endpoint_control(zone,end):
    audit=[]
    for i,a in enumerate(end['ab']):
        r,t,p=zone.inv.independent_endpoint(a,end['h'][i]);err=max(relative(r,end['rho'][i]),relative(t,end['temp'][i]));m=FrozenFreeEosMixture(a);rat=m.density_to_atomic_reference(r);hot_domain(rat,t)
        if zone.eos.calls+1>zone.eos.cap:raise ValueError('frozen native evaluation cap exceeded during two-cell endpoint audit')
        zone.eos.calls+=1;native,identity=native_states(zone.eos.driver,{'endpoint':(rat,t,m.eps)});q=native['endpoint'];e=m.specific_to_baryonic(q['energy'])-neutral_h2_offset(a);cv=m.specific_to_baryonic(q['cv']);cp=m.specific_to_baryonic(q['cp']);parity=max(relative(e,p['energy']),relative(cv,p['cv']),relative(q['pressure'],p['pressure']))
        step=1e-4;vals=[]
        for T in (t*math.exp(-step),t*math.exp(step)):
            rr,pp=zone.inv.invert_pressure(T,a);vals.append(enthalpy(pp,zone.p_ext,rr))
        fd=(vals[1]-vals[0])/(2*step*t);cp_err=relative(fd,cp);rate=bare_rates(t);public=coefficients(t)[list(RR)];rate_err=array_relative(rate,public)
        audit.append(dict(cell=i,independent_inversion=err,native_parser_relative=parity,cp_fd_relative=cp_err,bare_rate_public_relative=rate_err,native_identity=identity))
    return audit


def pure_analytic_control(zone,sol,accepted):
    max_y=0.;max_abs=0.;max_h=0.
    for t,q in zip(sol.t,accepted):
        y=analytic_exchange(zone.y0,t);h=analytic_exchange(zone.h0,t)
        max_y=max(max_y,array_relative(y,q['y']));max_abs=max(max_abs,maxabs(y-q['y']))
        max_h=max(max_h,max(abs(v-w)/max(abs(v-h0),abs(h0)*1e-6,1.) for v,w,h0 in zip(h,q['h'],zone.h0)))
    y=analytic_exchange(zone.y0,1.);h=analytic_exchange(zone.h0,1.);last=accepted[-1];inv=0.
    for i in range(2):
        X=np.asarray(zone.ab0[i].X,dtype=float).copy();X[list(ACTIVE)]=A[list(ACTIVE)]*y[i,list(ACTIVE)];ab=Abundances(tuple(X),zone.ab0[i].spectators);r,t,_=zone.inv.independent_endpoint(ab,h[i]);inv=max(inv,relative(r,last['rho'][i]),relative(t,last['temp'][i]))
    return dict(molar_relative=max_y,molar_abs=max_abs,enthalpy_exchange_relative=max_h,analytic_native_inversion_relative=inv)


def solve_control(driver,rho,temp,base,burn,method,step,*,jacobian_factory=None):
    eos=MeasuredNativeEOS(driver);zone=None;sol=None;explicit_jacobian=None;accepted=None;end=None;metrics=None;monotonic=None;stage='initial_setup';stage_calls={}
    def mark(name):
        nonlocal stage
        stage_calls[stage]=eos.calls;stage=name
    def diagnostic():
        out=dict(stage=stage,stage_cumulative_native_calls={**stage_calls,stage:eos.calls},point_requests=eos.point_requests,exact_cache_hits=eos.exact_cache_hits)
        if zone is not None:out.update(initial_Pext=zone.p_ext,rhs_calls=zone.rhs_calls,maximum_rhs_trial_tau=zone.maximum_rhs_trial_tau,inversion_requests=zone.inversion_requests)
        if explicit_jacobian is not None:
            out['supplied_jacobian']=explicit_jacobian.diagnostics()
            if stage!='complete' and accepted is not None and end is not None and metrics is not None:
                # Observational partial evidence only: never mark subsequent
                # independent quadrature/endpoint controls as completed.
                out['partial_accepted_state_audit']=dict(accepted_steps=len(accepted)-1,accepted_max=metrics,accepted_extents_monotonic=monotonic,
                    final_density=end['rho'].tolist(),final_temperature=end['temp'].tolist(),final_enthalpy=end['h'].tolist(),final_molar=end['y'].tolist(),
                    molar_change=(end['y']-zone.y0).tolist(),extents=end['ext'].tolist(),gross=end['gross'].tolist(),candidate_neutrino=end['nu'].tolist(),heat=end['heat'].tolist(),
                    neutral_energy_change=end['dE'].tolist(),work=end['work'].tolist(),enthalpy_change=end['dH'].tolist(),global_neutral_mass_release=end['rest'],
                    independent_quadrature_endpoint_qualified=False)
        if sol is not None:out.update(accepted_last_tau=float(sol.t[-1]),maximum_accepted_tau_step=float(max(np.diff(sol.t),default=0.)),accepted_step_history_sha256=sha256(np.asarray(sol.t,dtype='<f8').tobytes()).hexdigest())
        return out
    try:
        zone=TwoCell(rho,temp,base,eos);mark('ode_integration')
        # Baseline default adds no solver option and remains exactly the old
        # failed method control. Separate explicit research callbacks opt in.
        extra={}
        if jacobian_factory is not None:
            explicit_jacobian=jacobian_factory(zone,burn);extra['jac']=explicit_jacobian
        sol=solve_ivp(lambda t,s:zone.rhs(t,s,burn),(0.,1.),np.zeros(14),method=method,rtol=RTOL,atol=ATOL,max_step=step,dense_output=True,**extra)
        if not sol.success or sol.t[-1]!=1.:return dict(burn=burn,method=method,max_step=step,completed=False,qualified=False,message=sol.message,last_fraction=float(sol.t[-1]),native_calls=eos.calls,diagnostic=diagnostic())
        mark('accepted_state_audit');accepted=[zone.ledger(s,burn) for s in sol.y.T];end=accepted[-1];metrics=global_error_metrics(accepted);ext=end['ext'];all_ext=np.asarray([q['ext'] for q in accepted]);monotonic=not bool(np.any(np.diff(all_ext,axis=0)<0))
        mark('quadrature65');qa=zone.quadrature(sol,QUAD_COUNTS[0],burn);mark('quadrature129');qb=zone.quadrature(sol,QUAD_COUNTS[1],burn);ledger=independent_cell_ledgers(zone,end,qb);mark('independent_endpoint');audit=endpoint_control(zone,end);mark('pure_analytic');pure=None if burn else pure_analytic_control(zone,sol,accepted);mark('complete')
        # Use explicit physically scaled floors only for tiny mixing entries
        # (e.g. D), and preserve absolute per-cell species closure independently.
        refinements={k:array_relative(qa[k],qb[k]) for k in ('flux','mix','mix_h','work')}
        refinements['mix_scaled']=maxabs((qa['mix']-qb['mix'])/np.maximum(np.maximum(abs(qa['mix']),abs(qb['mix'])),1e-12))
        fmatch=array_relative(qb['flux'],ext);wmatch=array_relative(qb['work'],end['work']);total_gross=float(sum(end['gross']));total_heat=float(sum(end['heat']));rest=abs(end['rest']-total_gross)/max(abs(total_gross),float(sum(zone.e0))*1e-6,1.);energy=abs(sum(end['dE']+end['work'])-total_heat)/max(abs(total_heat),float(sum(zone.e0))*1e-6,1.)
        h_error=abs(sum(end['dH'])-total_heat)/max(abs(total_heat),float(sum(zone.h0))*1e-6,1.)
        gates=dict(accepted_extents_monotonic=monotonic,per_global_inventory=max(metrics[k] for k in ('baryon','charge','species'))<=ABS_LEDGER,accepted_global_energy=max(metrics[k] for k in ('global_energy_error','global_enthalpy_error'))<=ENERGY_TOL,
                   accepted_global_rest=metrics['global_rest_error']<=MASS_RELEASE_TOL,pressure_enthalpy=max(metrics[k] for k in ('pressure_error','source_enthalpy_error'))<=PRESSURE_H_TOL,
                   total_final_first_law=max(energy,h_error)<=ENERGY_TOL,total_final_rest=rest<=MASS_RELEASE_TOL,per_cell_independent_integrals=max(ledger['species_abs'],ledger['charge_abs'])<=ABS_LEDGER,
                   per_cell_independent_energy=max(ledger['energy_relative'],ledger['enthalpy_relative'])<=ENERGY_TOL,antisymmetric_transfer=ledger['mix_species_antisym_abs']<=ABS_LEDGER and ledger['mix_enthalpy_antisym_abs']==0.,
                   quadrature=max(refinements[k] for k in ('flux','mix_scaled','mix_h','work'))<=QUADRATURE_TOL and max(fmatch,wmatch)<=QUADRATURE_TOL,
                   independent_endpoint=max(a['independent_inversion'] for a in audit)<=INDEPENDENT_INVERSION_TOL and max(max(a['native_parser_relative'],a['bare_rate_public_relative']) for a in audit)<=PARSER_TOL and max(a['cp_fd_relative'] for a in audit)<=CV_TOL)
        if pure is not None:gates['pure_analytic']=pure['molar_relative']<=ANALYTIC_REL and pure['molar_abs']<=ABS_LEDGER and pure['enthalpy_exchange_relative']<=ANALYTIC_REL and pure['analytic_native_inversion_relative']<=ANALYTIC_INVERSION_REL
        gates={k:bool(v) for k,v in gates.items()};return dict(burn=burn,method=method,max_step=step,completed=True,qualified=all(gates.values()),gates=gates,native_calls=eos.calls,native_identity=eos.max_identity,max_newton_iterations=zone.max_newton,
            accepted_steps=len(sol.t)-1,nfev=sol.nfev,Pext=zone.p_ext,initial_density=zone.r0.tolist(),initial_temperature=zone.t0.tolist(),initial_enthalpy=zone.h0.tolist(),initial_molar=zone.y0.tolist(),final_density=end['rho'].tolist(),final_temperature=end['temp'].tolist(),final_enthalpy=end['h'].tolist(),final_molar=end['y'].tolist(),molar_change=(end['y']-zone.y0).tolist(),
            extents=ext.tolist(),gross=end['gross'].tolist(),candidate_neutrino=end['nu'].tolist(),heat=end['heat'].tolist(),neutral_energy_change=end['dE'].tolist(),work=end['work'].tolist(),enthalpy_change=end['dH'].tolist(),global_neutral_mass_release=end['rest'],total_rest_relative=rest,total_first_law_relative=energy,total_enthalpy_relative=h_error,
            fixed_inventory_exact=True,accepted_max=metrics,quadrature65={k:v.tolist() for k,v in qa.items()},quadrature129={k:v.tolist() for k,v in qb.items()},quadrature_refinements=refinements,flux_quadrature_relative=fmatch,work_quadrature_relative=wmatch,independent_cell_ledger=ledger,endpoint_audit=audit,pure_analytic=pure,diagnostic=diagnostic())
    except (ValueError,RuntimeError,OverflowError,FloatingPointError,subprocess.TimeoutExpired) as exc:return dict(burn=burn,method=method,max_step=step,completed=False,qualified=False,rejection=str(exc),native_calls=eos.calls,diagnostic=diagnostic())


def compare(a,b):
    keys=('final_density','final_temperature','final_enthalpy','final_molar','extents','heat','neutral_energy_change','work','enthalpy_change')
    out={k:array_relative(a[k],b[k]) for k in keys};aa=np.asarray(a['molar_change']);bb=np.asarray(b['molar_change']);out['molar_change']=float(np.max(abs(aa-bb)/np.maximum(np.maximum(abs(aa),abs(bb)),1e-18)))
    return out


def verify(new,old,profile,driver,author_archive,author,mass,report):
    verify_versions(new,old);authenticate(author_archive,ARCHIVE_SHA256)
    for f,h in AUTHOR_PINS.items():authenticate(author/f,h)
    table={tuple(map(int,l.split()[:2])):float(l.split()[2]) for l in authenticate(mass,MASS_SHA).read_text().splitlines()[5:]}
    p=Profile(profile);row=next(r for r in p.rows if int(r['zone'])==ZONE);rho=10**float(row['logRho']);temp=float(row['temperature']);base=physical_abundance(row,table)
    if max(abs(A@S))>0 or not np.array_equal(Z@S,[-1.,0.,0.]):raise ValueError('reduced stoichiometry invariant')
    results=[solve_control(driver,rho,temp,base,*s) for s in SOLVES];comparisons={}
    for name,i,j in [('pure_BDF_Radau',0,1),('burn_mix_BDF_refinement',2,3),('burn_mix_BDF_Radau',3,4)]:
        if results[i]['completed'] and results[j]['completed']:comparisons[name]=compare(results[i],results[j])
    equal_Pext=all(r['completed'] for r in results) and len({r['Pext'] for r in results})==1
    qualified=all(r['qualified'] for r in results) and equal_Pext and len(comparisons)==3 and max(v for c in comparisons.values() for v in c.values())<=METHOD_TOL
    out=dict(scope='manufactured equal baryonic mass common-pressure two-cell conservative exchange plus reduced bare pp-I; no convection, stellar structure, full network or MESA equivalence',zone=ZONE,profile_sha256=PROFILE_SHA,zones_sha256=ZONES_SHA,source_driver_sha256=PROBE_SHA,source_archive_sha256=ARCHIVE_SHA256,rate_source_sha256=DATA['rate_sha256'],mass_source_sha256=MASS_SHA,
        frozen=dict(reference_baryonic_density=rho,reference_temperature=temp,composition_exchange=DX,initial_temperature_log_offset=DLOGT,duration=DURATION,mix_factor=MIX_FACTOR,y_scale=Y_SCALE,h_scale=H_SCALE,rtol=RTOL,atol=ATOL,native_call_cap=NATIVE_CAP,solves=SOLVES,quadrature_counts=QUAD_COUNTS,newton_tolerance=NEWTON_TOL,newton_cap=NEWTON_CAP,damping=DAMPING,rho_log_margin=RHO_MARGIN_LN,independent_temperature_log_margin=INDEPENDENT_T_MARGIN,thresholds=dict(abs_inventory=ABS_LEDGER,energy=ENERGY_TOL,mass_release=MASS_RELEASE_TOL,pressure_enthalpy=PRESSURE_H_TOL,quadrature=QUADRATURE_TOL,method=METHOD_TOL,analytic_relative=ANALYTIC_REL,analytic_inversion=ANALYTIC_INVERSION_REL,parser=PARSER_TOL,cp=CV_TOL,independent_inversion=INDEPENDENT_INVERSION_TOL)),
        results=results,comparisons=comparisons,common_external_pressure_exact=bool(equal_Pext),completed_count=sum(r['completed'] for r in results),initialized_external_pressure_exact=(all('initial_Pext' in r['diagnostic'] for r in results) and len({r['diagnostic']['initial_Pext'] for r in results})==1),qualified=bool(qualified))
    report.write_text(json.dumps(out,indent=2,sort_keys=True,allow_nan=False)+'\n')


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    for n in ('new','old','profile','driver','author_archive','author','mass','report'):a.add_argument('--'+n.replace('_','-'),dest=n,type=Path,required=True)
    verify(**vars(a.parse_args()))
