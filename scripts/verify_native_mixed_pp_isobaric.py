"""Manufactured native mixed pp-I isobaric one-zone pressure/work ledger."""
import argparse
import json
import math
from pathlib import Path
import subprocess
import numpy as np
from scipy.integrate import solve_ivp,simpson
from scipy.optimize import brentq
from stel_evo.hydrogen import A,Z,SPECIES,MASS_EXCESS,MEV_PER_MOL,coefficients
from stel_evo.freeeos_mapping import FrozenFreeEosMixture
from verify_mesa_finite_core import Profile,ZONES_SHA
from verify_mesa_core_profile import PROFILE_SHA,PROBE_SHA,physical_abundance,verify_versions
from verify_mesa_builder_constraints import ARCHIVE_SHA256,MASS_SHA,authenticate
from verify_mesa_composition_energy import AUTHOR_PINS,native_states
from verify_native_mixed_pp import (ZONE,DURATION,T_MARGIN_LN,NATIVE_CAP,RTOL,ATOL,SOLVES,ABS_LEDGER,MASS_RELEASE_TOL,ENERGY_TOL,QUADRATURE_TOL,METHOD_TOL,PARSER_TOL,CV_TOL,P,D,H3,H4,RR,Q,NU,S,DATA,
    NativeEOS,ReducedZone,hot_domain,bare_rates,fluxes,equilibrium_seed,relative,neutral_h2_offset,compare)

RHO_MARGIN_LN=.02
NEWTON_TOL=1e-13
PRESSURE_H_TOL=1e-10
INDEPENDENT_T_MARGIN=.005
INDEPENDENT_INVERSION_TOL=1e-9
NEWTON_CAP=12
DAMPING=tuple(2.**(-i) for i in range(8))
VOLUME_SHA='a9baada89453c1184e47a103e8cfc50ee412022b57ef870f6defe56e1d9ebe49'


def enthalpy(point,p_ext,rho):return point['energy']+p_ext/rho


def pressure_enthalpy_jacobian(point,rho,temp,p_ext,h_scale):
    q=point['native'];chi_rho=q['chi_rho'];chi_t=q['chi_t']
    if min(chi_rho,q['cp'],point['cv'])<=0:raise ValueError('nonpositive native isobaric response')
    de_rho=point['atomic_factor']*q['energy_dlogrho']
    J=np.array([[chi_rho,chi_t],[(de_rho-p_ext/rho)/h_scale,point['cv']*temp/h_scale]])
    if not np.isfinite(J).all():raise ValueError('nonfinite pressure/enthalpy Jacobian')
    return J


class PressureEnthalpy:
    """Explicit bounded pressure/neutral enthalpy inversion, no source fallback."""
    def __init__(self,eos,rho,temp,initial):
        self.eos=eos;self.initial=initial;self.rho0=rho;self.temp0=temp;self.logs=np.log([rho,temp]);self.margin=np.array([RHO_MARGIN_LN,T_MARGIN_LN]);self.lo=self.logs-self.margin;self.hi=self.logs+self.margin
        self.point0=eos.point(rho,temp,initial);self.p_ext=self.point0['pressure'];self.h0=enthalpy(self.point0,self.p_ext,rho)
        if min(self.p_ext,self.h0)<=0:raise ValueError('invalid external pressure or initial enthalpy')
        pressure_enthalpy_jacobian(self.point0,rho,temp,self.p_ext,self.h0)
    def support(self,logs,ab):
        if not np.isfinite(logs).all() or np.any(logs<self.lo) or np.any(logs>self.hi):raise ValueError('fixed isobaric log-density/temperature bracket')
        rho,temp=map(math.exp,logs)
        if not 1<=rho<=200 or not 5e6<=temp<=4e7:raise ValueError('outside original bare-rate state domain')
        hot_domain(rho,temp);hot_domain(FrozenFreeEosMixture(ab).density_to_atomic_reference(rho),temp)
        return rho,temp
    def state(self,logs,ab,target):
        rho,temp=self.support(logs,ab);p=self.eos.point(rho,temp,ab)
        r=np.array([math.log(p['pressure']/self.p_ext),(enthalpy(p,self.p_ext,rho)-target)/self.h0])
        J=pressure_enthalpy_jacobian(p,rho,temp,self.p_ext,self.h0)
        if not np.isfinite(r).all():raise ValueError('nonfinite isobaric physical residual')
        return r,J,rho,temp,p
    def solve(self,ab,target,*,initial_logs=None):
        if not math.isfinite(target) or target<=0:raise ValueError('invalid physical enthalpy target')
        # Optional research numerical seed only; never modify physical bounds.
        logs=self.logs.copy() if initial_logs is None else np.asarray(initial_logs,dtype=float).copy()
        if logs.shape!=(2,):raise ValueError('invalid pressure/enthalpy numerical seed shape')
        r,J,rho,temp,p=self.state(logs,ab,target)
        for n in range(NEWTON_CAP+1):
            norm=float(max(abs(r)))
            if norm<=NEWTON_TOL:return rho,temp,p,n,norm
            if n==NEWTON_CAP:raise ValueError('frozen isobaric Newton iteration cap exceeded')
            try:step=np.linalg.solve(J,-r)
            except np.linalg.LinAlgError as exc:raise ValueError('singular native pressure/enthalpy Jacobian') from exc
            if not np.isfinite(step).all():raise ValueError('nonfinite isobaric Newton step')
            for damping in DAMPING:
                new=logs+damping*step
                try:self.support(new,ab)
                except ValueError:continue # proposed out-of-domain trial never evaluated
                rn,jn,rhon,tempn,pn=self.state(new,ab,target) # a source evaluator error, cap or unsupported mixture is fatal
                if max(abs(rn))<norm:
                    logs,r,J,rho,temp,p=new,rn,jn,rhon,tempn,pn;break
            else:raise ValueError('fixed source-support isobaric line search failed')
        raise AssertionError('unreachable Newton cap')
    def invert_pressure(self,temp,ab):
        lt=math.log(temp)
        def f(lr):
            rho,_=self.support(np.array([lr,lt]),ab);p=self.eos.point(rho,temp,ab)
            if p['native']['chi_rho']<=0:raise ValueError('nonmonotone native pressure')
            return math.log(p['pressure']/self.p_ext)
        a,b=float(self.lo[0]),float(self.hi[0]);fa,fb=f(a),f(b)
        if not fa<=0<=fb:raise ValueError('independent pressure inversion outside fixed density bracket')
        lr=brentq(f,a,b,xtol=2e-14,rtol=1e-15);rho=math.exp(lr);return rho,self.eos.point(rho,temp,ab)
    def independent_endpoint(self,ab,target):
        # Independent fixed narrower T aperture avoids forcing invalid opposite
        # rectangle corners. It was fixed before model output, not centered on
        # the Newton result. All rho/T trial support remains unchanged.
        lt0=float(self.logs[1]);a,b=lt0-INDEPENDENT_T_MARGIN,lt0+INDEPENDENT_T_MARGIN
        def f(lt):
            temp=math.exp(lt);rho,p=self.invert_pressure(temp,ab)
            if p['native']['cp']<=0:raise ValueError('nonmonotone native isobaric enthalpy')
            return (enthalpy(p,self.p_ext,rho)-target)/self.h0
        fa,fb=f(a),f(b)
        if not fa<=0<=fb:raise ValueError('independent enthalpy inversion outside fixed validation aperture')
        lt=brentq(f,a,b,xtol=2e-14,rtol=1e-15);temp=math.exp(lt);rho,p=self.invert_pressure(temp,ab)
        return rho,temp,p


class IsobaricZone(ReducedZone):
    def __init__(self,rho,temp,initial,eos):
        super().__init__(rho,temp,initial,eos)
        self.inversion=PressureEnthalpy(eos,rho,temp,initial)
        self.p_ext=self.inversion.p_ext;self.h0=self.inversion.h0
        self.max_newton=0
    def thermal(self,state):
        ab,ext=self.composition(state);gross=float(ext@Q);nu=float(ext@NU);heat=gross-nu;target=self.h0+heat
        if np.array_equal(state,np.zeros(3)):return ab,ext,self.rho,self.temp0,self.point0,gross,nu,heat
        rho,temp,p,n,res=self.inversion.solve(ab,target);self.max_newton=max(self.max_newton,n)
        return ab,ext,rho,temp,p,gross,nu,heat
    def rhs(self,_,state):
        ab,ext,rho,temp,p,gross,nu,heat=self.thermal(state);y=ab.Y;rates=bare_rates(temp);f=fluxes(rho,rates,y)
        eq=.5*(rates[0]/rates[1])*y[P];diff=-f[0]*math.expm1(float(state[0])-math.log(eq/self.y0[D]))
        result=np.array([DURATION*diff/y[D],DURATION*f[0]/self.scale,DURATION*f[2]/self.scale])
        if not np.isfinite(result).all():raise ValueError('nonfinite isobaric reduced RHS')
        return result
    def ledger(self,state):
        ab,ext,rho,temp,p,gross,nu,heat=self.thermal(state);y=ab.Y;delta=y-self.y0
        baryon=abs(float(A@y)+ab.spectator_baryon_fraction-1.);charge=abs(ab.electron_fraction-self.initial.electron_fraction+ext[0]);stoich=float(np.max(abs(delta-S@ext)))
        fixed=[i for i in range(len(A)) if i not in (P,D,H3,H4)]
        if tuple(ab.X[i] for i in fixed)!=tuple(self.initial.X[i] for i in fixed) or ab.spectators!=self.initial.spectators:raise ValueError('fixed composition inventory changed')
        rest=float(MASS_EXCESS@(self.y0-y)*MEV_PER_MOL);deltae=p['energy']-self.e0;work=self.p_ext*(1/rho-1/self.rho);deltah=enthalpy(p,self.p_ext,rho)-self.h0
        error=abs(deltae+work-heat)/max(abs(heat),abs(self.e0)*1e-6,1.)
        pr=abs(p['pressure']/self.p_ext-1);hr=abs(deltah-heat)/self.h0
        if np.any(ext<0) or np.any(y<0) or max(baryon,charge,stoich)>ABS_LEDGER or error>ENERGY_TOL or max(pr,hr)>PRESSURE_H_TOL:raise ValueError('accepted isobaric state fails mass/charge/extent/pressure/enthalpy/work gate')
        return dict(ab=ab,ext=ext,rho=rho,temp=temp,point=p,gross=gross,nu=nu,heat=heat,rest=rest,deltae=deltae,work=work,deltah=deltah,baryon=baryon,charge=charge,stoich=stoich,scaled_energy_error=error,pressure_relative=pr,enthalpy_relative=hr)
    def integrated_flux_work(self,sol,count):
        ts=np.linspace(0,1,count);vals=[];press=[];specific_volume=[]
        for t in ts:
            ab,ext,rho,temp,p,gross,nu,heat=self.thermal(sol.sol(t));vals.append(fluxes(rho,bare_rates(temp),ab.Y));press.append(p['pressure']);specific_volume.append(1/rho)
        # Independent native gas+rad pressure path, not the fixed Pext analytic
        # work expression. The quasi-static pressure trace should make them equal.
        work=math.fsum((a+b)/2*dv for a,b,dv in zip(press[:-1],press[1:],np.diff(specific_volume)))
        return simpson(np.asarray(vals),x=ts,axis=0)*DURATION,work


def endpoint_audit(zone,end):
    ab=end['ab'];target=zone.h0+end['heat'];rho,temp,p=zone.inversion.independent_endpoint(ab,target)
    inv=max(relative(rho,end['rho']),relative(temp,end['temp']))
    m=FrozenFreeEosMixture(ab);rat=m.density_to_atomic_reference(rho);hot_domain(rat,temp)
    if zone.eos.calls+1>zone.eos.cap:raise ValueError('frozen native evaluation cap exceeded during endpoint parser audit')
    zone.eos.calls+=1;native,identity=native_states(zone.eos.driver,{'endpoint':(rat,temp,m.eps)});q=native['endpoint']
    ene=m.specific_to_baryonic(q['energy'])-neutral_h2_offset(ab);cp=m.specific_to_baryonic(q['cp']);cv=m.specific_to_baryonic(q['cv'])
    parser=max(relative(ene,p['energy']),relative(q['pressure'],p['pressure']),relative(cv,p['cv']))
    h=1e-4;values=[]
    for t in (temp*math.exp(-h),temp*math.exp(h)):
        r,pt=zone.inversion.invert_pressure(t,ab);values.append(enthalpy(pt,zone.p_ext,r))
    fd=(values[1]-values[0])/(2*h*temp);cp_error=relative(fd,cp)
    rates=bare_rates(temp);project=coefficients(temp)[list(RR)];parity=max(relative(a,b) for a,b in zip(rates,project))
    if inv>INDEPENDENT_INVERSION_TOL or parser>PARSER_TOL or cp_error>CV_TOL or parity>PARSER_TOL:raise ValueError('independent isobaric endpoint EOS/Cp/rate audit failed')
    return dict(independent_inversion_relative=inv,parser_relative=parser,cp_fd_relative=cp_error,bare_rate_public_relative=parity,native_identity=identity)


def solve_isobaric(driver,rho,temp,initial,method,step):
    eos=NativeEOS(driver)
    try:
        zone=IsobaricZone(rho,temp,initial,eos);sol=solve_ivp(zone.rhs,(0.,1.),np.zeros(3),method=method,rtol=RTOL,atol=ATOL,max_step=step,dense_output=True)
        if not sol.success or sol.t[-1]!=1.:return dict(method=method,max_step=step,qualified=False,message=sol.message,last_fraction=float(sol.t[-1]),native_calls=eos.calls)
        accepted=[zone.ledger(s) for s in sol.y.T];end=accepted[-1];ext=end['ext'];all_ext=np.array([x['ext'] for x in accepted])
        if np.any(np.diff(all_ext,axis=0)<0):raise ValueError('accepted isobaric reaction extents are not monotonic')
        rest=abs(end['gross']-end['rest'])/max(abs(end['gross']),1e-300);energy=abs(end['deltae']+end['work']-end['heat'])/max(abs(end['heat']),1e-300);en=abs(end['deltah']-end['heat'])/max(abs(end['heat']),1e-300)
        a,wa=zone.integrated_flux_work(sol,17);b,wb=zone.integrated_flux_work(sol,33);q=max(relative(v,w) for v,w in zip(b,ext));qr=max(relative(v,w) for v,w in zip(a,b));work=relative(wb,end['work']);wr=relative(wa,wb)
        audit=endpoint_audit(zone,end)
        if max(rest/MASS_RELEASE_TOL,energy/ENERGY_TOL,en/ENERGY_TOL,q/QUADRATURE_TOL,qr/QUADRATURE_TOL,work/QUADRATURE_TOL,wr/QUADRATURE_TOL)>1:raise ValueError('final isobaric rest/first-law/work/flux quadrature gate failed')
        y=end['ab'].Y
        return dict(method=method,max_step=step,qualified=True,accepted_steps=len(sol.t)-1,nfev=sol.nfev,native_calls=eos.calls,native_identity=eos.max_identity,max_newton_iterations=zone.max_newton,
            initial_temperature=temp,final_temperature=end['temp'],initial_density=rho,final_density=end['rho'],external_pressure=zone.p_ext,initial_energy=zone.e0,final_energy=end['point']['energy'],initial_enthalpy=zone.h0,final_enthalpy=enthalpy(end['point'],zone.p_ext,end['rho']),
            initial_atomic_factor=zone.point0['atomic_factor'],final_atomic_factor=end['point']['atomic_factor'],initial_fluxes=zone.f0.tolist(),initial_d=zone.y0[D],final_abundance={SPECIES[i]:float(y[i]) for i in (P,D,H3,H4)},change_abundance={SPECIES[i]:float(y[i]-zone.y0[i]) for i in (P,D,H3,H4)},
            extents=ext.tolist(),gross=end['gross'],candidate_neutrino=end['nu'],deposited_heat=end['heat'],neutral_energy_change=end['deltae'],pressure_work=end['work'],enthalpy_change=end['deltah'],neutral_mass_release=end['rest'],mass_release_relative=rest,final_first_law_relative=energy,final_enthalpy_relative=en,
            max_baryon_abs=max(x['baryon'] for x in accepted),max_charge_abs=max(x['charge'] for x in accepted),max_stoich_abs=max(x['stoich'] for x in accepted),max_accepted_energy_scaled=max(x['scaled_energy_error'] for x in accepted),max_pressure_relative=max(x['pressure_relative'] for x in accepted),max_enthalpy_relative=max(x['enthalpy_relative'] for x in accepted),fixed_composition_exact=True,
            temperature_range=[min(x['temp'] for x in accepted),max(x['temp'] for x in accepted)],density_range=[min(x['rho'] for x in accepted),max(x['rho'] for x in accepted)],atomic_density_range=[min(x['point']['atomic_density'] for x in accepted),max(x['point']['atomic_density'] for x in accepted)],
            quadrature17=a.tolist(),quadrature33=b.tolist(),quadrature_relative=q,quadrature_refinement=qr,work_quadrature17=wa,work_quadrature33=wb,work_quadrature_relative=work,work_quadrature_refinement=wr,endpoint_audit=audit)
    except (ValueError,RuntimeError,OverflowError,FloatingPointError,subprocess.TimeoutExpired) as exc:return dict(method=method,max_step=step,qualified=False,rejection=str(exc),native_calls=eos.calls)


def compare_isobaric(a,b):
    out=compare(a,b)
    out.update({k:relative(a[k],b[k]) for k in ('final_density','pressure_work','enthalpy_change')});return out


def verify(new,old,profile,driver,author_archive,author,mass,volume_report,report):
    verify_versions(new,old);authenticate(author_archive,ARCHIVE_SHA256)
    for f,h in AUTHOR_PINS.items():authenticate(author/f,h)
    mass_table={tuple(map(int,l.split()[:2])):float(l.split()[2]) for l in authenticate(mass,MASS_SHA).read_text().splitlines()[5:]}
    p=Profile(profile);row=next(r for r in p.rows if int(r['zone'])==ZONE);rho=10**float(row['logRho']);temp=float(row['temperature']);initial=equilibrium_seed(physical_abundance(row,mass_table),temp)
    if max(abs(A@S))>0 or not np.array_equal(Z@S,[-1.,0.,0.]):raise ValueError('reduced source stoichiometry invariant')
    initial_rates=bare_rates(temp);pcoef=coefficients(temp)[list(RR)];rate_parity=max(relative(v,w) for v,w in zip(initial_rates,pcoef))
    if rate_parity>PARSER_TOL:raise ValueError('initial independent bare rate parity failed')
    results=[solve_isobaric(driver,rho,temp,initial,method,step) for method,step in SOLVES]
    comparisons={};qualified=all(r['qualified'] for r in results);fixed_volume=None
    # The external fixed-volume result is opened only after all new solves;
    # it is a comparison, never an input to Pext, state, or objective.
    previous=json.loads(authenticate(volume_report,VOLUME_SHA).read_text())
    if not previous['qualified']:raise ValueError('prior fixed-volume report not qualified')
    if qualified:
        comparisons={'BDF_refinement':compare_isobaric(results[0],results[1]),'BDF_Radau':compare_isobaric(results[1],results[2])}
        qualified=max(v for d in comparisons.values() for v in d.values())<=METHOD_TOL
        a=results[1];b=previous['results'][1];fixed_volume=dict(volume_final_temperature=b['final_temperature'],isobaric_final_temperature=a['final_temperature'],volume_deposited_heat=b['deposited_heat'],isobaric_deposited_heat=a['deposited_heat'],isobaric_final_density=a['final_density'],volume_initial_density=rho,volume_work=0.,isobaric_work=a['pressure_work'])
    out=dict(scope='manufactured constant external pressure reduced bare pp-I native mixed one-zone; PdV and neutral enthalpy ledger only, not full stellar or MESA model',zone=ZONE,profile_sha256=PROFILE_SHA,zones_sha256=ZONES_SHA,source_driver_sha256=PROBE_SHA,source_archive_sha256=ARCHIVE_SHA256,rate_source_sha256=DATA['rate_sha256'],mass_source_sha256=MASS_SHA,prior_volume_report_sha256=VOLUME_SHA,
            frozen=dict(initial_baryonic_density=rho,initial_temperature=temp,duration=DURATION,rho_log_margin=RHO_MARGIN_LN,temperature_log_margin=T_MARGIN_LN,independent_temperature_log_margin=INDEPENDENT_T_MARGIN,rtol=RTOL,atol=ATOL,native_call_cap=NATIVE_CAP,solves=SOLVES,newton_tolerance=NEWTON_TOL,newton_cap=NEWTON_CAP,damping=DAMPING,thresholds=dict(abs_ledger=ABS_LEDGER,mass_release=MASS_RELEASE_TOL,energy=ENERGY_TOL,quadrature=QUADRATURE_TOL,method=METHOD_TOL,parser=PARSER_TOL,cp=CV_TOL,pressure_enthalpy=PRESSURE_H_TOL,independent_inversion=INDEPENDENT_INVERSION_TOL)),
            initial_bare_rate_parity=rate_parity,results=results,comparisons=comparisons,fixed_volume_comparison=fixed_volume,qualified=bool(qualified))
    report.write_text(json.dumps(out,indent=2,sort_keys=True,allow_nan=False)+'\n')


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    for n in ('new','old','profile','driver','author_archive','author','mass','volume_report','report'):a.add_argument('--'+n.replace('_','-'),dest=n,type=Path,required=True)
    verify(**vars(a.parse_args()))
