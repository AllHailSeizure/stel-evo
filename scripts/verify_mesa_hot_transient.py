"""Explicit hypothetical, source-limited nonstationary trace burning controls."""
import argparse
from collections import Counter
import json
import math
from pathlib import Path
import tempfile

import numpy as np
from scipy.integrate import solve_ivp
from stel_evo import hydrogen as h
from verify_mesa_hot_core_burning import (
    authenticated,inventory,raw_network,source_table,rates_decimal,independent_lambdas,
    relative,close_max,PARENTS,ARCHIVE,TRACE,MEV,
)

ORIGINAL_SHA='fca3450688671ccbf8669a8719da30fcb90f0f08f091919ef5644ffc7845d953'
LOCALIZATION_SHA='0df18f35a7aeaac152be6cfffb670839e208303c5ada0bf4ab78d58876ae921a'
ZONES=(607,635,663,691,719,747,777)
O17=(0.,1e-4,1e-3)
ROUTES=('bare','bare_s13')
DURATION=1e10
RTOL=1e-9
ATOL=1e-24
METHOD_GATE=1e-4
Y_FLOOR=1e-12
EXTENT_FLOOR=1e-24
ENERGY_FLOOR=1e-12


def scalar(x):
    if isinstance(x,np.generic):return x.item()
    raise TypeError(f'unsupported report value: {type(x).__name__}')


def composition(parent,o17):
    if o17 not in O17:raise ValueError('not a frozen O17 bracket')
    x=dict(parent);x.update(dict.fromkeys(TRACE,0.));x['o16']-=o17;x['o17']=o17
    if min(x.values())<0 or abs(math.fsum(x.values())-1)>1e-10:raise ValueError('invalid hypothetical O replacement')
    return x


def destruction_coefficients(y,l,reactions):
    # First-order individual loss coefficients from the exact reaction graph.
    # No steady-trace solve or inferred equilibrium abundance.
    result=dict.fromkeys(TRACE,0.)
    for r in reactions:
        count=Counter(r['reactants']);products=Counter(r['products'])
        for s in TRACE:
            loss=count[s]-products[s]
            if not loss>0:continue
            if count[s]!=1:raise ValueError('nonlinear trace destruction coefficient')
            result[s]+=loss*l[r['id']]*math.prod(y[n]**m for n,m in count.items() if n!=s)
    if min(result.values())<=0:raise ValueError('nonpositive trace destruction coefficient')
    return result


class Reference:
    """Independent raw-coefficient source graph and reaction extent integration."""
    def __init__(self,reactions,nuclides,mass,rates,rho,T,route,table,initial):
        self.r=reactions;self.nz=nuclides;self.m=mass;self.rates=rates;self.rho=rho;self.T=T
        self.route=route;self.table=table
        self.species=tuple(n for n in nuclides if n not in ('ne20','mg24'))
        self.a=np.array([nuclides[s][0] for s in self.species],float);self.z=np.array([nuclides[s][1] for s in self.species],float)
        self.mass=np.array([float(mass[nuclides[s]]) for s in self.species])
        self.spectators={s:initial[s] for s in ('ne20','mg24')}
        self.q=[];self.nu=[];self.pp=[];self.weak=[];self.graph=[]
        for rx in reactions:
            self.q.append(float(sum(mass[nuclides[s]] for s in rx['reactants'])-sum(mass[nuclides[s]] for s in rx['products'])))
            self.nu.append(rx['neutrino_mev']);self.pp.append(rx['group']=='pp');self.weak.append(rx['weak']!='none')
            counts=Counter(rx['products']);counts.subtract(rx['reactants']);self.graph.append([counts[s] for s in self.species])
        self.q=np.array(self.q);self.nu=np.array(self.nu);self.pp=np.array(self.pp);self.weak=np.array(self.weak);self.S=np.array(self.graph).T
        self.y0=np.array([initial[s]/nuclides[s][0] for s in self.species])
        self.baryon_spectators=math.fsum(self.spectators.values())

    def abundance(self,x):
        return h.Abundances.from_mass_fractions({s:x[s] for s in self.species},spectators=tuple(h.SpectatorIsotope(s,*self.nz[s],float(self.m[self.nz[s]]),x[s],'AME2020 exact') for s in self.spectators))

    def flux(self,y):
        x={s:float(v*a) for s,v,a in zip(self.species,y,self.a)}
        x.update(self.spectators)
        ydict,l,ye,hp=independent_lambdas(x,self.nz,self.r,self.rates,self.rho,self.T,self.route,self.table)
        return np.array([l[r['id']]*math.prod(ydict[s] for s in r['reactants']) for r in self.r]),ydict,l,hp

    def rhs(self,_,state):
        f,*_=self.flux(state[:len(self.a)])
        return np.r_[self.S@f,f]

    def energy(self,ext):
        values=ext*(self.q-self.nu)*MEV
        return np.array([float(self.q@ext*MEV),float(self.nu@ext*MEV),math.fsum(values),math.fsum(values[self.pp]),math.fsum(values[~self.pp])])

    def audit(self,y,ext,initial=None):
        if initial is None:initial=self.y0
        energy=self.energy(ext)
        baryon=abs(float(self.a@y)+self.baryon_spectators-1)
        delta=y-initial;expected=self.S@ext
        stoich=close_max(delta,expected,Y_FLOOR)
        charge=abs(float(self.z@delta)+math.fsum(ext[self.weak]))/max(abs(math.fsum(ext[self.weak])),Y_FLOOR)
        mass_energy=float(self.mass@(initial-y)*MEV)
        mass_error=relative(mass_energy,energy[0],ENERGY_FLOOR)
        gates=dict(nonnegative=bool(min(y)>=0 and min(ext)>=0),baryon=baryon<=1e-10,stoichiometry=stoich<=METHOD_GATE,weak_charge=charge<=METHOD_GATE,rest_energy=bool(energy[0]<=1e9 or mass_error<=1e-5))
        return dict(qualified=all(gates.values()),gates=gates,baryon=baryon,stoichiometry=stoich,charge=charge,mass_energy_residual=mass_error,small_burn_mass_cancellation_exempt=bool(energy[0]<=1e9),energy=energy.tolist())

    def local(self,x):
        y=np.array([x[s]/a for s,a in zip(self.species,self.a)])
        f,yd,l,hp=self.flux(y)
        rhs=self.S@f;energy=self.energy(f)
        state=h.evaluate(self.rho,self.T,self.abundance(x),screening='none',be7_capture=self.candidate if self.route=='bare_s13' else None)
        obs=np.array([state.gross_erg_g_s,state.reaction_neutrino_erg_g_s,state.heat_erg_g_s,state.pp_heat_erg_g_s,state.cno_heat_erg_g_s])
        rate_error=close_max(h.coefficients(self.T),[self.rates[r['id']] for r in self.r],1e-300)
        flux_error=close_max(state.flux,f,1e-40)
        rhs_error=close_max(state.dydt,rhs,1e-40)
        rhs_term_error=float(np.max(abs(state.dydt-rhs)/np.maximum(np.sum(abs(self.S*f[None,:]),axis=1),1e-40)))
        energy_error=close_max(obs,energy,1e-20)
        baryon=abs(float(self.a@rhs))/max(math.fsum(abs(rhs*self.a)),1e-40)
        charge=abs(float(self.z@rhs)+math.fsum(f[self.weak]))/max(math.fsum(abs(rhs*self.z))+math.fsum(f[self.weak]),1e-40)
        destroy=destruction_coefficients(yd,l,self.r)
        time={s:1/(v*DURATION) for s,v in destroy.items()}
        category={s:'fast' if v<.01 else 'slow' if v>1 else 'intermediate' for s,v in time.items()}
        gates=dict(rate=rate_error<=1e-6,flux=flux_error<=1e-6,rhs=rhs_error<=1e-5,energy=energy_error<=1e-5,baryon=baryon<=1e-12,weak_charge=charge<=1e-12)
        return dict(qualified=all(gates.values()),gates=gates,rate=rate_error,flux=flux_error,rhs=rhs_error,rhs_term_scaled_diagnostic=rhs_term_error,energy_error=energy_error,baryon=baryon,charge=charge,energy=energy.tolist(),trace_destruction_over_duration=time,timescale_class=category)

    def native(self,x,dt):
        return h.burn(self.rho,self.T,self.abundance(x),dt,screening='none',rtol=RTOL,atol=ATOL,method='BDF',max_retries=3,be7_capture=self.candidate if self.route=='bare_s13' else None)

    def independent(self):
        initial=np.r_[self.y0,np.zeros(len(self.r))]
        result=solve_ivp(self.rhs,(0,DURATION),initial,method='Radau',rtol=RTOL,atol=ATOL,max_step=DURATION)
        if not result.success or result.t[-1]!=DURATION or not np.all(np.isfinite(result.y)) or np.min(result.y)<0:
            raise ValueError(f'independent Radau accepted-state positivity/convergence failure: success={result.success}, terminal={result.t[-1]:.17g}, minimum={np.min(result.y):.17g}')
        Y=result.y[:len(self.a)];ext=result.y[len(self.a):]
        drift=float(np.max(abs(self.a@Y+self.baryon_spectators-1)))
        if drift>1e-10:raise ValueError('independent Radau baryon drift')
        return Y[:,-1],ext[:,-1],drift,len(result.t)-1

    def transient(self,x):
        # Every case is attempted independently; preserve all method rejections.
        out={};states={}
        try:
            a=self.native(x,DURATION)
            states['bdf']=(np.asarray(a.abundances.Y),np.asarray(a.reaction_extent))
            out['bdf']=dict(audit=self.audit(*states['bdf']),accepted_steps=a.accepted_steps,attempts=a.attempts,reported_baryon_drift=a.max_baryon_drift,reported_mass_energy_residual=a.energy_residual,reported_energy=[a.gross_erg_g,a.reaction_neutrino_erg_g,a.heat_erg_g,a.pp_heat_erg_g,a.cno_heat_erg_g])
        except (ValueError,h.BurningError,OverflowError,FloatingPointError) as exc:out['bdf']=dict(rejection=str(exc))
        try:
            a=self.native(x,DURATION/2);mid={s:float(v) for s,v in zip(self.species,a.abundances.X)};mid.update(self.spectators)
            b=self.native(mid,DURATION/2)
            states['bdf_half']=(np.asarray(b.abundances.Y),np.asarray(a.reaction_extent)+np.asarray(b.reaction_extent))
            energy=np.array([a.gross_erg_g,a.reaction_neutrino_erg_g,a.heat_erg_g,a.pp_heat_erg_g,a.cno_heat_erg_g])+np.array([b.gross_erg_g,b.reaction_neutrino_erg_g,b.heat_erg_g,b.pp_heat_erg_g,b.cno_heat_erg_g])
            out['bdf_half']=dict(audit=self.audit(*states['bdf_half']),accepted_steps=a.accepted_steps+b.accepted_steps,attempts=[a.attempts,b.attempts],reported_baryon_drift=max(a.max_baryon_drift,b.max_baryon_drift),reported_mass_energy_residual=max(a.energy_residual,b.energy_residual),reported_energy=energy.tolist())
        except (ValueError,h.BurningError,OverflowError,FloatingPointError) as exc:out['bdf_half']=dict(rejection=str(exc))
        try:
            y,ext,drift,steps=self.independent();states['radau']=(y,ext);out['radau']=dict(audit=self.audit(y,ext),accepted_steps=steps,reported_baryon_drift=drift)
        except (ValueError,OverflowError,FloatingPointError) as exc:out['radau']=dict(rejection=str(exc))
        for name,(y,ext) in states.items():
            out[name].update(endpoint_Y=y.tolist(),extents=ext.tolist())
            if 'reported_energy' in out[name]:
                error=close_max(out[name]['reported_energy'],self.energy(ext),ENERGY_FLOOR)
                out[name]['reported_energy_parity']=error
                out[name]['audit']['gates']['reported_energy']=error<=1e-5
                out[name]['audit']['qualified']&=error<=1e-5
            endpoint={s:float(v*a) for s,v,a in zip(self.species,y,self.a)};endpoint.update(self.spectators)
            try:out[name]['endpoint_local']=self.local(endpoint)
            except (ValueError,h.BurningError,OverflowError,FloatingPointError) as exc:out[name]['endpoint_local']=dict(qualified=False,rejection=str(exc))
        comparisons={}
        for first,second in (('bdf','radau'),('bdf','bdf_half')):
            if first not in states or second not in states:continue
            y1,e1=states[first];y2,e2=states[second]
            errs=dict(abundance=close_max(y1,y2,Y_FLOOR),extent=close_max(e1,e2,EXTENT_FLOOR),energy=close_max(self.energy(e1),self.energy(e2),ENERGY_FLOOR))
            comparisons[first+'_'+second]=dict(errors=errs,qualified=max(errs.values())<=METHOD_GATE)
        qualified=len(states)==3 and all(v['audit']['qualified'] and v['endpoint_local']['qualified'] for v in out.values()) and len(comparisons)==2 and all(a['qualified'] for a in comparisons.values())
        return dict(methods=out,comparisons=comparisons,qualified=qualified)


def summarize_local(entries,dm):
    valid=[a for a in entries if 'local' in a]
    passed=[a for a in valid if a['local']['qualified']]
    def integrate(samples):return math.fsum(a['local']['energy'][2]*float(dm[a['zone']-1]) for a in samples)
    return dict(evaluated=len(valid),qualified=len(passed),conditional_heat_integral_all_evaluated=integrate(valid),conditional_heat_integral_qualified=integrate(passed),rejections=dict(Counter(a['rejection'] for a in entries if 'rejection' in a)),failed_gates=dict(Counter(g for a in valid for g,ok in a['local']['gates'].items() if not ok)))


def run(profile,definition,rate,massfile,h5,original,localization,report):
    old=json.loads(authenticated(original,ORIGINAL_SHA));loc=json.loads(authenticated(localization,LOCALIZATION_SHA))
    if not loc['original_all_six_rejections_reproduced'] or any(old['summary'][r][a]['qualified_count']!=0 for r in ('bare','bare_s13','weak_s13') for a in ('proportional','proton_only')):raise ValueError('original negative not authenticated')
    rows,t,d,dm,admitted,_=inventory(profile,definition)
    reactions,nuclides,mass,coef=raw_network(rate,massfile)
    out={r:{str(x):[] for x in O17} for r in ROUTES};summary={}
    with tempfile.TemporaryDirectory() as directory:
        candidate,table=source_table(h5,directory)
        for j in np.flatnonzero(admitted):
            zone=int(j+1);parent={s:float(rows[j][k]) for s,k in zip(PARENTS,ARCHIVE)};rates=rates_decimal(coef,float(t[j]))
            for r in ROUTES:
                for o17 in O17:
                    item=dict(zone=zone,initial_O17=o17)
                    try:
                        x=composition(parent,o17);ref=Reference(reactions,nuclides,mass,rates,float(d[j]),float(t[j]),r,table,x);ref.candidate=candidate
                        item['local']=ref.local(x)
                        if zone in ZONES:
                            # Only attempt local-source-qualified conditional initial states.
                            if item['local']['qualified']:item['transient']=ref.transient(x)
                            else:item['transient']=dict(qualified=False,rejection='initial local source gate rejected')
                    except (ValueError,h.BurningError,OverflowError,FloatingPointError) as exc:item['rejection']=str(exc)
                    out[r][str(o17)].append(item)
            if zone in ZONES:print('completed frozen transient zone',zone,flush=True)
    for r,by_x in out.items():
        summary[r]={}
        for o17,entries in by_x.items():
            local=summarize_local(entries,dm);dyn=[a for a in entries if a['zone'] in ZONES];local['dynamic_qualified']=sum(a.get('transient',{}).get('qualified',False) for a in dyn)
            local['dynamic_rejections']={str(a['zone']):a.get('rejection') or a.get('transient',{}).get('rejection') or {k:v.get('rejection',v.get('audit',{}).get('gates')) for k,v in a.get('transient',{}).get('methods',{}).items()} for a in dyn if not a.get('transient',{}).get('qualified',False)}
            summary[r][o17]=local
        # Exact paired zones, conditional sensitivity only; no extrapolation.
        paired=[]
        for items in zip(*(by_x[str(x)] for x in O17)):
            if len({a['zone'] for a in items})!=1:raise ValueError('bracket zone alignment')
            if all(a.get('local',{}).get('qualified',False) for a in items):
                energies=[a['local']['energy'][2] for a in items]
                entry=dict(zone=items[0]['zone'],local_heat=list(energies),local_relative=[relative(v,energies[0],1e-20) for v in energies],local_signed_relative=[v/energies[0]-1 if energies[0]!=0 else None for v in energies])
                if all(a.get('transient',{}).get('qualified',False) for a in items):
                    methods=[a['transient']['methods']['bdf'] for a in items]
                    energies=[a['audit']['energy'][2] for a in methods]
                    terminal=[a['endpoint_local']['energy'][2] for a in methods]
                    entry.update(dynamic_energy=energies,dynamic_energy_relative=[relative(v,energies[0],ENERGY_FLOOR) for v in energies],dynamic_energy_signed=[v/energies[0]-1 if energies[0]!=0 else None for v in energies],terminal_heat=terminal,terminal_heat_relative=[relative(v,terminal[0],1e-20) for v in terminal])
                paired.append(entry)
        summary[r]['paired_sensitivity']=paired
        dynamic=[v for v in paired if 'dynamic_energy' in v]
        # Integrals over exact common admitted samples only; seven dynamic
        # shells are not a quadrature of an evolved star.
        aggregate={}
        for field,records in (('local_heat',paired),('dynamic_energy',dynamic),('terminal_heat',dynamic)):
            values=[math.fsum(a[field][i]*float(dm[a['zone']-1]) for a in records) for i in range(len(O17))]
            aggregate[field]=dict(count=len(records),values=values,signed_relative=[v/values[0]-1 if values[0]!=0 else None for v in values])
        summary[r]['paired_mass_weighted_samples']=aggregate
    result=dict(scope='conditional fixed T/rho short transient; no reconstructed abundance, true uncertainty, screening or stellar evolution',original_sha256=ORIGINAL_SHA,localization_sha256=LOCALIZATION_SHA,duration=DURATION,zones=list(ZONES),summary=summary,results=out)
    Path(report).write_text(json.dumps(result,sort_keys=True,indent=2,allow_nan=False,default=scalar)+'\n')
    print(json.dumps({r:{x:v for x,v in s.items() if x!='paired_sensitivity'} for r,s in summary.items()},indent=2,default=scalar))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ('profile','definition','rate','massfile','h5','original','localization','report'):p.add_argument('--'+k,required=True)
    run(**vars(p.parse_args()))
