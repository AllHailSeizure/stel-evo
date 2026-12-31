"""Manufactured mixed pp-I one-zone native EOS evolution; no default route."""
import argparse
from importlib.resources import files
import json
import math
from pathlib import Path
import subprocess
import numpy as np
from scipy.integrate import solve_ivp,simpson
from scipy.optimize import brentq
from stel_evo.hydrogen import Abundances,A,Z,SPECIES,REACTIONS,Q_MEV,NU_MEV,MASS_EXCESS,MEV_PER_MOL,coefficients
from stel_evo.freeeos_mapping import FrozenFreeEosMixture
from verify_mesa_finite_core import Profile,ZONES_SHA
from verify_mesa_core_profile import PROFILE_SHA,PROBE_SHA,physical_abundance,verify_versions
from verify_mesa_builder_constraints import ARCHIVE_SHA256,MASS_SHA,authenticate,evaluate
from verify_mesa_composition_energy import AUTHOR_PINS,H2_GAUGE_PER_MOL,native_states

ZONE=764
DURATION=1e11
T_MARGIN_LN=.02
NATIVE_CAP=5000
RTOL=1e-7
ATOL=1e-9
SOLVES=(('BDF',.25),('BDF',.125),('Radau',.125))
ABS_LEDGER=1e-12
MASS_RELEASE_TOL=1e-6
ENERGY_TOL=1e-6
QUADRATURE_TOL=1e-4
METHOD_TOL=1e-4
PARSER_TOL=1e-12
CV_TOL=1e-5
P,D,H3,H4=tuple(SPECIES.index(k) for k in ('p','d','he3','he4'))
RR=tuple(REACTIONS.index(k) for k in ('pp','pd','he3he3'))
DATA=json.loads(files('stel_evo').joinpath('hydrogen_rates.json').read_text())
Q=np.array([Q_MEV[i] for i in RR])*MEV_PER_MOL
NU=np.array([NU_MEV[i] for i in RR])*MEV_PER_MOL
S=np.zeros((len(A),3));S[[P,D,H3,H4],:]=[[-2,-1,2],[1,-1,0],[0,1,-2],[0,0,1]]


def relative(a,b):
    return abs(a-b)/max(abs(a),abs(b),1e-300)


def bare_rates(temp):
    """Scalar original stored source rates, only the three declared channels."""
    if not math.isfinite(temp) or not 5e6<=temp<=4e7:raise ValueError('outside candidate rate T domain')
    t=temp*1e-9;terms=(1.,1/t,t**(-1/3),t**(1/3),t,t**(5/3),math.log(t))
    rates=np.array([math.fsum(math.exp(math.fsum(a*b for a,b in zip(s['a'],terms))) for s in DATA['reactions'][i]['sets']) for i in RR])
    if not np.isfinite(rates).all() or min(rates)<=0:raise ValueError('nonpositive/nonfinite bare rate')
    return rates


def fluxes(rho,rates,y):
    if not 1<=rho<=200 or not np.isfinite(y).all() or min(y)<0:raise ValueError('invalid reduced-network state')
    p,d,h3=y[P],y[D],y[H3]
    return np.array([.5*rho*rates[0]*p*p,rho*rates[1]*p*d,.5*rho*rates[2]*h3*h3])


def equilibrium_seed(ab,temp):
    """Analytic initial bare pp/pD balance only; no later equilibrium assumption."""
    y=ab.Y.copy();rates=bare_rates(temp)
    if y[D]!=0:raise ValueError('archived source unexpectedly contains explicit D')
    k=rates[0]/rates[1];h=A[P]*y[P]+A[D]*y[D]
    y[P]=h/(1+k);y[D]=.5*k*y[P]
    if min(y[P],y[D],y[H3],y[H4])<=0:raise ValueError('invalid positive reduced PPI seed')
    X=np.asarray(ab.X,dtype=float).copy();X[[P,D]]=A[[P,D]]*y[[P,D]]
    return Abundances(tuple(X),ab.spectators)


def neutral_h2_offset(ab):
    # Original FreeEOS treats all H isotopes as elemental H. Its one source
    # molecular ground-state offset is proportional to H nuclei, not H mass.
    return H2_GAUGE_PER_MOL*(math.fsum(float(v) for v,z in zip(ab.Y,Z) if z==1)+math.fsum(s.Y for s in ab.spectators if s.Z==1))


def hot_domain(rho,temp):
    if min(rho,temp)<=0 or not np.isfinite([rho,temp]).all():raise ValueError('nonpositive/native EOS coordinate')
    lr=math.log10(rho);lt=math.log10(temp);q=lr-2*lt+12
    if not(-.25<=lr<=2.3 and 6.5<=lt<=7.3 and -1.25<=q<=-.18):raise ValueError(f'outside original hot source EOS domain logRho={lr} logT={lt} logQ={q}')


class NativeEOS:
    """Opt-in external original FreeEOS state; no source-table fallback."""
    def __init__(self,driver,cap=NATIVE_CAP):
        self.driver=authenticate(driver,PROBE_SHA).resolve(strict=True);self.cap=cap;self.calls=0;self.cache={};self.max_identity=0.
    def point(self,rho,temp,ab):
        hot_domain(rho,temp);m=FrozenFreeEosMixture(ab);rat=m.density_to_atomic_reference(rho);hot_domain(rat,temp)
        key=(float(rho),float(temp),ab.X,ab.spectators)
        if key not in self.cache:
            if self.calls>=self.cap:raise ValueError('frozen native evaluation cap exceeded')
            self.calls+=1;q=evaluate(self.driver,rat,temp,m.eps);self.max_identity=max(self.max_identity,max(q['identity'].values()))
            if abs(q['rho']/rat-1)>1e-8:raise ValueError('native atomic density inversion mismatch')
            raw=m.specific_to_baryonic(q['energy']);cv=m.specific_to_baryonic(q['cv']);neutral=raw-neutral_h2_offset(ab)
            if not np.isfinite([raw,cv,neutral,q['pressure']]).all() or min(cv,neutral,q['pressure'])<=0:raise ValueError('invalid native neutral thermodynamic point')
            self.cache[key]=dict(energy=neutral,raw_energy=raw,cv=cv,pressure=q['pressure'],atomic_factor=m.atomic_mass_factor,atomic_density=rat,native=q)
        return self.cache[key]


class ReducedZone:
    def __init__(self,rho,temp,initial,eos):
        if not 1<=rho<=200:raise ValueError('outside candidate rate density domain')
        self.rho=rho;self.temp0=temp;self.initial=initial;self.y0=initial.Y;self.eos=eos
        self.point0=eos.point(rho,temp,initial);self.e0=self.point0['energy'];self.l0=math.log(temp);self.bounds=(self.l0-T_MARGIN_LN,self.l0+T_MARGIN_LN)
        self.f0=fluxes(rho,bare_rates(temp),self.y0);self.scale=max(self.f0[0],self.f0[2])*DURATION
        if self.scale<=0 or relative(self.f0[0],self.f0[1])>1e-14:raise ValueError('initial bare equilibrium / scale mismatch')
        if not eos.point(rho,math.exp(self.bounds[0]),initial)['energy']<self.e0<eos.point(rho,math.exp(self.bounds[1]),initial)['energy']:raise ValueError('original T bracket not monotone')
    def composition(self,state):
        if not np.isfinite(state).all():raise ValueError('nonfinite reduced coordinates')
        # Log D is positive without clipping. Track two extent coordinates;
        # the pD extent follows exact D balance, not a kinetic approximation.
        yd=self.y0[D]*math.exp(float(state[0]));pp=float(state[1])*self.scale;hh=float(state[2])*self.scale;pd=pp+self.y0[D]-yd
        ext=np.array([pp,pd,hh]);y=self.y0.copy()
        y[P]=self.y0[P]-2*pp-pd+2*hh;y[D]=yd;y[H3]=self.y0[H3]+pd-2*hh;y[H4]=self.y0[H4]+hh
        if min(y[P],y[D],y[H3],y[H4])<=0:raise ValueError('nonpositive reduced isotope state')
        # The other species, including supported fixed metal inventory, remain
        # bit-for-bit unchanged. Solver trial extents may be negative; accepted
        # extents are separately strictly checked, never clipped/renormalized.
        X=np.asarray(self.initial.X,dtype=float).copy();X[[P,D,H3,H4]]=A[[P,D,H3,H4]]*y[[P,D,H3,H4]]
        ab=Abundances(tuple(X),self.initial.spectators)
        return ab,ext
    def thermal(self,state):
        ab,ext=self.composition(state);gross=float(ext@Q);nu=float(ext@NU);heat=gross-nu;target=self.e0+heat
        if np.array_equal(state,np.zeros(3)):return ab,ext,self.temp0,self.point0,gross,nu,heat
        def f(lt):return (self.eos.point(self.rho,math.exp(lt),ab)['energy']-target)/self.e0
        lo,hi=self.bounds;a,b=f(lo),f(hi)
        if not a<=0<=b:raise ValueError('fixed neutral-energy T bracket failed')
        lt=brentq(f,lo,hi,xtol=2e-14,rtol=1e-15);temp=math.exp(lt);p=self.eos.point(self.rho,temp,ab)
        return ab,ext,temp,p,gross,nu,heat
    def rhs(self,_,state):
        ab,ext,temp,p,gross,nu,heat=self.thermal(state);y=ab.Y;rates=bare_rates(temp);f=fluxes(self.rho,rates,y)
        eq=.5*(rates[0]/rates[1])*y[P]
        # Stable near equilibrium; this is exact f_pp-f_pD, not an imposed
        # equilibrium constraint after t=0. Difference uses expm1 of log ratio.
        diff=-f[0]*math.expm1(float(state[0])-math.log(eq/self.y0[D]))
        result=np.array([DURATION*diff/y[D],DURATION*f[0]/self.scale,DURATION*f[2]/self.scale])
        if not np.isfinite(result).all():raise ValueError('nonfinite reduced RHS')
        return result
    def ledger(self,state):
        ab,ext,temp,p,gross,nu,heat=self.thermal(state);y=ab.Y;delta=y-self.y0
        baryon=abs(float(A@y)+ab.spectator_baryon_fraction-1.);charge=abs(ab.electron_fraction-self.initial.electron_fraction+ext[0]);stoich=float(np.max(abs(delta-S@ext)))
        rest=float(MASS_EXCESS@(self.y0-y)*MEV_PER_MOL);deltae=p['energy']-self.e0;err=abs(deltae-heat)/max(abs(heat),abs(self.e0)*1e-6,1.)
        fixed=[i for i in range(len(A)) if i not in (P,D,H3,H4)]
        if tuple(ab.X[i] for i in fixed)!=tuple(self.initial.X[i] for i in fixed) or ab.spectators!=self.initial.spectators:
            raise ValueError('fixed composition inventory changed')
        if (np.any(ext<0) or np.any(y<0) or max(baryon,charge,stoich)>ABS_LEDGER or err>ENERGY_TOL):raise ValueError('accepted reduced state fails mass/charge/extent/energy gate')
        return dict(ab=ab,ext=ext,temp=temp,point=p,gross=gross,nu=nu,heat=heat,rest=rest,deltae=deltae,baryon=baryon,charge=charge,stoich=stoich,scaled_energy_error=err)
    def integrated_flux(self,sol,count):
        ts=np.linspace(0,1,count);vals=[]
        for t in ts:
            ab,ext,temp,p,gross,nu,heat=self.thermal(sol.sol(t));vals.append(fluxes(self.rho,bare_rates(temp),ab.Y))
        return simpson(np.asarray(vals),x=ts,axis=0)*DURATION


def endpoint_audit(zone,end):
    ab=end['ab'];temp=end['temp'];m=FrozenFreeEosMixture(ab);rho=m.density_to_atomic_reference(zone.rho);h=1e-4
    req={key:(rho,T,m.eps) for key,T in [('center',temp),('minus',temp*math.exp(-h)),('plus',temp*math.exp(h))]}
    for _,(r,t,_) in req.items():hot_domain(r,t);hot_domain(zone.rho,t)
    if zone.eos.calls+len(req)>zone.eos.cap:raise ValueError('frozen native evaluation cap exceeded during endpoint audit')
    zone.eos.calls+=len(req)
    native,identity=native_states(zone.eos.driver,req);center=native['center'];point=end['point'];neutral=m.specific_to_baryonic(center['energy'])-neutral_h2_offset(ab)
    cp=m.specific_to_baryonic(center['cv']);fd=m.specific_to_baryonic(native['plus']['energy']-native['minus']['energy'])/(2*h*temp)
    parser=max(relative(neutral,point['energy']),relative(cp,point['cv']),relative(center['pressure'],point['pressure']))
    diff=relative(fd,cp);rates=bare_rates(temp);project=coefficients(temp)[list(RR)];rate_parity=max(relative(a,b) for a,b in zip(rates,project))
    if parser>PARSER_TOL or diff>CV_TOL or rate_parity>PARSER_TOL:raise ValueError('independent endpoint EOS/rate audit failed')
    return dict(parser_relative=parser,cv_fd_relative=diff,bare_rate_public_relative=rate_parity,native_identity=identity)


def solve_control(driver,rho,temp,initial,method,step):
    eos=NativeEOS(driver);zone=None
    try:
        zone=ReducedZone(rho,temp,initial,eos)
        sol=solve_ivp(zone.rhs,(0.,1.),np.zeros(3),method=method,rtol=RTOL,atol=ATOL,max_step=step,dense_output=True)
        if not sol.success or sol.t[-1]!=1.:return dict(method=method,max_step=step,qualified=False,message=sol.message,last_fraction=float(sol.t[-1]),native_calls=eos.calls)
        accepted=[zone.ledger(s) for s in sol.y.T];end=accepted[-1];ext=end['ext'];all_ext=np.array([x['ext'] for x in accepted])
        if np.any(np.diff(all_ext,axis=0)<0):raise ValueError('accepted reduced reaction extents are not monotonic')
        rest_err=abs(end['gross']-end['rest'])/max(abs(end['gross']),1e-300);energy_err=abs(end['deltae']-end['heat'])/max(abs(end['heat']),1e-300);a=zone.integrated_flux(sol,17);b=zone.integrated_flux(sol,33)
        qerr=max(relative(v,w) for v,w in zip(b,ext));qref=max(relative(v,w) for v,w in zip(a,b));audit=endpoint_audit(zone,end)
        if max(rest_err/MASS_RELEASE_TOL,energy_err/ENERGY_TOL,qerr/QUADRATURE_TOL,qref/QUADRATURE_TOL)>1:raise ValueError('final rest/thermal/flux quadrature gate failed')
        endY=end['ab'].Y;out=dict(method=method,max_step=step,qualified=True,accepted_steps=len(sol.t)-1,nfev=sol.nfev,native_calls=eos.calls,native_identity=eos.max_identity,
            initial_temperature=temp,final_temperature=end['temp'],initial_energy=zone.e0,final_energy=end['point']['energy'],initial_atomic_factor=zone.point0['atomic_factor'],final_atomic_factor=end['point']['atomic_factor'],
            initial_fluxes=zone.f0.tolist(),initial_d=zone.y0[D],final_abundance={SPECIES[i]:float(endY[i]) for i in (P,D,H3,H4)},change_abundance={SPECIES[i]:float(endY[i]-zone.y0[i]) for i in (P,D,H3,H4)},
            extents=ext.tolist(),gross=end['gross'],candidate_neutrino=end['nu'],deposited_heat=end['heat'],neutral_energy_change=end['deltae'],neutral_mass_release=end['rest'],mass_release_relative=rest_err,final_energy_relative=energy_err,
            max_baryon_abs=max(x['baryon'] for x in accepted),max_charge_abs=max(x['charge'] for x in accepted),max_stoich_abs=max(x['stoich'] for x in accepted),max_accepted_energy_scaled=max(x['scaled_energy_error'] for x in accepted),fixed_composition_exact=True,
            temperature_range=[min(x['temp'] for x in accepted),max(x['temp'] for x in accepted)],atomic_density_range=[min(x['point']['atomic_density'] for x in accepted),max(x['point']['atomic_density'] for x in accepted)],
            quadrature17=a.tolist(),quadrature33=b.tolist(),quadrature_relative=qerr,quadrature_refinement=qref,endpoint_audit=audit)
        return out
    except (ValueError,RuntimeError,OverflowError,FloatingPointError,subprocess.TimeoutExpired) as exc:
        return dict(method=method,max_step=step,qualified=False,rejection=str(exc),native_calls=eos.calls)


def compare(a,b):
    out={k:relative(a[k],b[k]) for k in ('final_temperature','deposited_heat','neutral_energy_change')}
    out['extents']=max(relative(v,w) for v,w in zip(a['extents'],b['extents']))
    out['final_abundances']=max(relative(v,b['final_abundance'][k]) for k,v in a['final_abundance'].items())
    out['abundance_changes']=max(relative(v,b['change_abundance'][k]) for k,v in a['change_abundance'].items())
    return out


def verify(new,old,profile,driver,author_archive,author,mass,report):
    verify_versions(new,old);authenticate(author_archive,ARCHIVE_SHA256)
    for f,h in AUTHOR_PINS.items():authenticate(author/f,h)
    mass_table={tuple(map(int,l.split()[:2])):float(l.split()[2]) for l in authenticate(mass,MASS_SHA).read_text().splitlines()[5:]}
    p=Profile(profile);row=next(r for r in p.rows if int(r['zone'])==ZONE);rho=10**float(row['logRho']);temp=float(row['temperature']);initial=equilibrium_seed(physical_abundance(row,mass_table),temp)
    if max(abs(A@S))>0 or not np.array_equal(Z@S,[-1.,0.,0.]):raise ValueError('reduced source stoichiometry invariant')
    initial_rates=bare_rates(temp);pcoef=coefficients(temp)[list(RR)];rate_parity=max(relative(v,w) for v,w in zip(initial_rates,pcoef))
    if rate_parity>PARSER_TOL:raise ValueError('initial independent bare rate parity failed')
    results=[solve_control(driver,rho,temp,initial,method,step) for method,step in SOLVES]
    comparisons={};qualified=all(r['qualified'] for r in results)
    if qualified:
        comparisons={'BDF_refinement':compare(results[0],results[1]),'BDF_Radau':compare(results[1],results[2])}
        qualified=max(v for d in comparisons.values() for v in d.values())<=METHOD_TOL
    out=dict(scope='manufactured fixed-volume mixed pp-I reduced native source EOS only; not stellar evolution, full network, screening, weak-rate closure or MESA equivalence',zone=ZONE,profile_sha256=PROFILE_SHA,zones_sha256=ZONES_SHA,
            source_driver_sha256=PROBE_SHA,source_archive_sha256=ARCHIVE_SHA256,rate_source_sha256=DATA['rate_sha256'],mass_source_sha256=MASS_SHA,
            frozen=dict(baryonic_density=rho,temperature=temp,duration=DURATION,temperature_log_margin=T_MARGIN_LN,rtol=RTOL,atol=ATOL,native_call_cap=NATIVE_CAP,solves=SOLVES,thresholds=dict(abs_ledger=ABS_LEDGER,mass_release=MASS_RELEASE_TOL,energy=ENERGY_TOL,quadrature=QUADRATURE_TOL,method=METHOD_TOL,parser=PARSER_TOL,cv=CV_TOL)),
            initial_abundances={SPECIES[i]:float(v) for i,v in enumerate(initial.Y) if v>0},fixed_spectator_mass_fractions={s.name:s.X for s in initial.spectators},initial_bare_rate_parity=rate_parity,results=results,comparisons=comparisons,qualified=bool(qualified))
    report.write_text(json.dumps(out,indent=2,sort_keys=True,allow_nan=False)+'\n')


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    for n in ('new','old','profile','driver','author_archive','author','mass','report'):a.add_argument('--'+n.replace('_','-'),dest=n,type=Path,required=True)
    verify(**vars(a.parse_args()))
