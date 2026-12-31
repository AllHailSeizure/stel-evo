"""Frozen conditional stationary trace audit; never a historical abundance fit."""
import argparse
from collections import Counter
from decimal import Decimal as D, localcontext
from hashlib import sha256
from importlib.resources import files
import json
import math
from pathlib import Path
import tempfile

import numpy as np
from scipy.interpolate import RegularGridInterpolator
from stel_evo import hydrogen as h
from stel_evo.be7_capture import Be7CaptureTable

PROFILE_SHA='1a04ac50da99d9d6727ba75638a3433296dd2d841907cb4d32feecfeb7d6d52b'
DEFINITION_SHA='2f5a5d3a843d278494676d1115c112f36d64b5aa32d1e2ddbcea7d5493c3cf7f'
MASS_SHA='2f202b6407b9c47bcf390445c663d783280fb4636d44891ad8f902fe91f68959'
RATE_SHA='24e1f37c502cf8521109b7dd91cb73d2d4acf38f94ffd1fe1fb1e4beec3ba862'
MANIFEST_SHA='1d8e7f4089be4f2ad907aa975ef7b2133b073a514e2e45b60a0e92cbd889a3ad'
H5_SHA='d7a4c9e995eda50a568be968a5b3fa953711e09f695b12c71370d07b1f40b5ef'
ZONE_SHA='92fe0458022284d69b84beb5213084fe94322b09ecde162d531359df61703874'
MEV=1.602176634e-6*6.02214076e23
PARENTS=('p','he3','he4','c12','n14','o16','ne20','mg24')
ARCHIVE=('h1',*PARENTS[1:])
TRACE=('d','li7','be7','b8','n13','c13','o15','n15','f17','o17')
CATS=('pp','cno','tri_alpha','c_alpha','n_alpha','o_alpha','ne_alpha','na_alpha','mg_alpha','si_alpha','s_alpha','ar_alpha','ca_alpha','ti_alpha','cr_alpha','fe_co_ni','c12_c12','c12_o16','o16_o16','pnhe4','photo','ni56_co56','co56_fe56','other')
ROUTES=('bare','bare_s13','weak_s13')
ALLOCATIONS=('proportional','proton_only')
SECONDS_PER_YEAR=31557600.
# Independent physical constants in cgs, matching frozen numerical convention.
E=4.80320471257e-10; K=1.380649e-16; MU=1.66053906660e-24


def authenticated(path,digest):
    p=Path(path); b=p.read_bytes()
    if sha256(b).hexdigest()!=digest:raise ValueError('source digest mismatch: '+p.name)
    return b


def raw_network(rate_file,mass_file):
    data=files('stel_evo').joinpath('hydrogen_rates.json').read_bytes()
    if sha256(data).hexdigest()!=MANIFEST_SHA:raise ValueError('candidate manifest drift')
    manifest=json.loads(data); mass={}
    for line in authenticated(mass_file,MASS_SHA).decode().splitlines()[5:]:
        a,z,m=line.split();mass[int(a),int(z)]=D(m)
    nuclides={k['name']:(k['A'],k['Z']) for k in manifest['isotopes']}
    nuclides.update(ne20=(20,10),mg24=(24,12))
    rows=authenticated(rate_file,RATE_SHA).decode().splitlines()
    counts={1:(1,1),2:(1,2),3:(1,3),4:(2,1),5:(2,2),6:(2,3),7:(2,4),8:(3,1),9:(3,2),10:(4,2),11:(1,4)}
    reactions=manifest['reactions']; group={}
    for r in reactions:
        group.setdefault((tuple(sorted(r['reactants'])),tuple(sorted(r['products']))),[]).append(r)
    actual={r['id']:[] for r in reactions}
    for j in range(0,len(rows),4):
        nr,np_=counts[int(rows[j])]
        hdr=rows[j+1];names=[hdr[i:i+5].strip() for i in range(5,35,5) if hdr[i:i+5].strip()]
        key=tuple(sorted(names[:nr])),tuple(sorted(names[nr:]))
        if len(names)!=nr+np_ or key not in group or hdr[48:49]=='v':continue
        label=hdr[43:50].strip(); weak=hdr[47]=='w';tag=hdr[43:47].strip()
        for r in group[key]:
            # Independent physical graph and weak classification; avoid silently
            # merging pp and pep, which have identical nuclear reactants/products.
            want=r['weak']
            if (want=='none' and weak) or (want=='capture' and tag!='ec') or (want=='beta_plus' and (not weak or tag=='ec')):continue
            coef=tuple(D(rows[j+2][i:i+13]) for i in range(0,52,13))+tuple(D(rows[j+3][i:i+13]) for i in range(0,39,13))
            actual[r['id']].append((label,coef))
    for r in reactions:
        rid=r['id']; expected=[(s['label'],tuple(D(str(x)) for x in s['a'])) for s in r['sets']]
        if sorted(actual[rid])!=sorted(expected):raise ValueError('raw REACLIB mismatch: '+rid)
        delta_a=sum(nuclides[s][0] for s in r['products'])-sum(nuclides[s][0] for s in r['reactants'])
        delta_z=sum(nuclides[s][1] for s in r['products'])-sum(nuclides[s][1] for s in r['reactants'])
        q=sum(mass[nuclides[s]] for s in r['reactants'])-sum(mass[nuclides[s]] for s in r['products'])
        if delta_a!=0 or delta_z!=(0 if r['weak']=='none' else -1) or abs(q-D(str(r['q_mev'])))>D('1e-12'):raise ValueError('independent AME2020/weak charge or baryon mismatch')
    return reactions,nuclides,mass,actual


def rates_decimal(actual,t):
    with localcontext() as ctx:
        ctx.prec=60
        x=D(str(t))*D('1e-9'); root=x**(D(1)/D(3)); f=(D(1),1/x,1/root,root,x,x*root*root,x.ln())
        return {rid:float(sum(sum(a*b for a,b in zip(cs,f)).exp() for _,cs in sets)) for rid,sets in actual.items()}


def source_table(path,directory):
    import h5py
    authenticated(path,H5_SHA)
    with h5py.File(path,'r') as f:
        t=np.log10(f['T9s'][:])+9;d=f['lYeRhos'][:];v=f['lcapture'][:].T
        nu=10**(f['lneutrino'][:]-f['lcapture'][:])
    if v.shape!=(51,72) or np.max(abs(nu-.814))>1e-12 or max(abs(t-np.arange(40,91)/10))>1e-12 or max(abs(d-np.arange(-41,31)/10))>1e-12:raise ValueError('S13 source grid')
    tab=Path(directory)/'conversion.tsv'
    tab.write_text('recno\tlog(rho/mue)\tlog(T)\tlog(r)\n'+''.join(f'{i*72+j+1}\t{ld:.1f}\t{lt:.1f}\t{v[i,j]:.3f}\n' for i,lt in enumerate(t) for j,ld in enumerate(d)),encoding='ascii')
    candidate=Be7CaptureTable(tab)
    # Independent native source arrays, not the candidate loader's arrays.
    interp=RegularGridInterpolator((np.arange(40,91)/10,np.arange(-41,31)/10),v,bounds_error=True)
    return candidate,lambda rhoe,T:float(10**interp((math.log10(T),math.log10(rhoe))))


def allocate(parent,trace,mode,nuclides):
    tx=math.fsum(nuclides[s][0]*trace[s] for s in TRACE)
    if not math.isfinite(tx) or tx<0 or tx>1e-3:raise ValueError('trace mass above frozen 1e-3 cap')
    if mode=='proportional':out={s:parent[s]*(1-tx) for s in PARENTS}
    elif mode=='proton_only':out=dict(parent);out['p']-=tx
    else:raise ValueError('unknown allocation')
    out.update({s:nuclides[s][0]*trace[s] for s in TRACE})
    if min(out.values())<0 or abs(math.fsum(out.values())-1)>1e-10:raise ValueError('baryonic allocation failed')
    return out


def independent_lambdas(x,nuclides,reactions,rates,rho,T,route,table):
    y={s:v/nuclides[s][0] for s,v in x.items()}
    ye=math.fsum(y[s]*nuclides[s][1] for s in y)
    moment=math.fsum(y[s]*(nuclides[s][1]+nuclides[s][1]**2) for s in y)
    # Classical weak exponent; reject every reachable positive-reservoir branch,
    # including traces even on a zero initial iterate. No assumption of plasma validity.
    unit=E*E/(K*T)*math.sqrt(4*math.pi*E*E*rho/(MU*K*T)*moment)
    result={};exponents={}
    for r in reactions:
        rid=r['id'];c=Counter(r['reactants']);capture=r['weak']=='capture'
        charges=[nuclides[s][1] for s in r['reactants']]+([-1] if capture else [])
        hp=0. if rid=='be7ec' else unit*sum(a*b for j,a in enumerate(charges) for b in charges[j+1:])
        exponents[rid]=hp
        lam=rates[rid]*rho**(sum(c.values())-1+capture)/math.prod(math.factorial(i) for i in c.values())*(ye if capture else 1.)
        if rid=='be7ec' and route!='bare':lam=table(rho*ye,T)
        if route=='weak_s13':lam*=math.exp(hp)
        result[rid]=lam
    if route=='weak_s13' and max(map(abs,exponents.values()))>.2:raise ValueError('weak Debye exponent exceeds 0.2 for reachable graph')
    return y,result,ye,exponents


def explicit_balance(y,l):
    f=lambda r,*reactants:l[r]*math.prod(y[s] for s in reactants)
    p=y['p']
    destruction=dict(d=l['pd']*p,be7=l['be7ec']+l['be7p']*p,li7=l['li7p']*p,b8=l['b8decay'],n13=l['n13decay'],c13=l['c13p']*p,o15=l['o15decay'],n15=(l['n15pa']+l['n15pg'])*p,f17=l['f17decay'],o17=l['o17pa']*p)
    if min(destruction.values())<=0:raise ValueError('no positive trace destruction')
    o={}
    o['d']=(f('pp','p','p')+f('pep','p','p'))/destruction['d']
    o['be7']=f('he3he4','he3','he4')/destruction['be7']
    o['li7']=o['be7']*l['be7ec']/destruction['li7']
    o['b8']=o['be7']*l['be7p']*p/destruction['b8']
    o['n13']=f('c12p','p','c12')/destruction['n13']
    o['c13']=o['n13']*l['n13decay']/destruction['c13']
    o['o15']=f('n14p','p','n14')/destruction['o15']
    o['n15']=o['o15']*l['o15decay']/destruction['n15']
    o['f17']=f('o16p','p','o16')/destruction['f17']
    o['o17']=o['f17']*l['f17decay']/destruction['o17']
    return o,destruction


def linear_balance(y,l,reactions):
    # Independent stoichiometric affine matrix, no use of explicit balance equations.
    b=np.zeros(len(TRACE));A=np.zeros((len(TRACE),len(TRACE)))
    for r in reactions:
        c=Counter(r['reactants']);s=Counter(r['products']);s.subtract(c)
        v=np.array([s[n] for n in TRACE])
        coefficient=l[r['id']]*math.prod(y[n]**q for n,q in c.items() if n not in TRACE)
        transient=[n for n in c if n in TRACE]
        if not transient:b+=v*coefficient
        elif len(transient)==1 and c[transient[0]]==1:A[:,TRACE.index(transient[0])]+=v*coefficient
        else:raise ValueError('nonlinear trace reaction')
    return dict(zip(TRACE,np.linalg.solve(A,-b)))


def scalar(x):
    if isinstance(x,np.generic):return x.item()
    raise TypeError(f'unsupported report value: {type(x).__name__}')

def relative(a,b,floor):return abs(a-b)/max(abs(b),floor)
def close_max(x,y,floor):return max(relative(a,b,floor) for a,b in zip(x,y))


def one_state(parent,rho,T,age,reactions,nuclides,mass,rates,route,allocation,table,candidate):
    trace=dict.fromkeys(TRACE,0.)
    for i in range(100):
        x=allocate(parent,trace,allocation,nuclides)
        y,l,ye,exponents=independent_lambdas(x,nuclides,reactions,rates,rho,T,route,table)
        new,destruction=explicit_balance(y,l)
        change=max(relative(new[s],trace[s],1e-30) for s in TRACE)
        trace=new
        if change<=1e-10:break
    else:raise ValueError('trace fixed-point nonconvergence')
    x=allocate(parent,trace,allocation,nuclides)
    y,l,ye,exponents=independent_lambdas(x,nuclides,reactions,rates,rho,T,route,table)
    check,destroy=explicit_balance(y,l);linear=linear_balance(y,l,reactions)
    trace_error=max(relative(trace[s],check[s],1e-30) for s in TRACE)
    linear_error=max(relative(trace[s],linear[s],1e-30) for s in TRACE)
    f=[];terms={s:[] for s in h.SPECIES};gross=[];nu=[];pp=[];cno=[];charge=[]
    for r in reactions:
        rate=l[r['id']]*math.prod(y[s] for s in r['reactants']);f.append(rate)
        c=Counter(r['products']);c.subtract(r['reactants'])
        for s in terms:terms[s].append(c[s]*rate)
        q=float(sum(mass[nuclides[s]] for s in r['reactants'])-sum(mass[nuclides[s]] for s in r['products']))
        gross.append(rate*q*MEV);nu.append(rate*r['neutrino_mev']*MEV)
        (pp if r['group']=='pp' else cno).append(gross[-1]-nu[-1])
        if r['weak']!='none':charge.append(rate)
    rhs={s:math.fsum(v) for s,v in terms.items()};trace_res=max(abs(rhs[s])/max(math.fsum(map(abs,terms[s])),1e-40) for s in TRACE)
    b=math.fsum(rhs[s]*nuclides[s][0] for s in rhs)/max(math.fsum(abs(rhs[s])*nuclides[s][0] for s in rhs),1e-40)
    q=math.fsum(rhs[s]*nuclides[s][1] for s in rhs)+math.fsum(charge)
    q/=max(math.fsum(abs(rhs[s])*nuclides[s][1] for s in rhs)+math.fsum(charge),1e-40)
    age_fraction=max(1/v for v in destroy.values())/age
    abund=h.Abundances.from_mass_fractions({s:x[s] for s in h.SPECIES},spectators=tuple(h.SpectatorIsotope(s,*nuclides[s],float(mass[nuclides[s]]),x[s],'AME2020 exact') for s in ('ne20','mg24')))
    # Pass actual installed evaluator every non-rejected composition.
    actual=h.evaluate(rho,T,abund,screening='weak_debye' if route=='weak_s13' else 'none',be7_capture=None if route=='bare' else candidate)
    independent=[math.fsum(gross),math.fsum(nu),math.fsum(pp)+math.fsum(cno),math.fsum(pp),math.fsum(cno)]
    observed=[actual.gross_erg_g_s,actual.reaction_neutrino_erg_g_s,actual.heat_erg_g_s,actual.pp_heat_erg_g_s,actual.cno_heat_erg_g_s]
    rate_error=close_max(h.coefficients(T),[rates[r['id']] for r in reactions],1e-300)
    flux_error=close_max(actual.flux,f,1e-40)
    # For a near-exact cancellation, scale by sum of absolute terms;
    # additionally preserve the literal original net-RHS scale error.
    rhs_net_error=close_max(actual.dydt,[rhs[s] for s in h.SPECIES],1e-40)
    rhs_term_error=max(abs(v-rhs[s])/max(math.fsum(map(abs,terms[s])),1e-40) for v,s in zip(actual.dydt,h.SPECIES))
    energy_error=close_max(observed,independent,1e-20)
    gates=dict(rate=rate_error<=1e-6,flux=flux_error<=1e-6,rhs_net=rhs_net_error<=1e-5,rhs_terms=rhs_term_error<=1e-5,energy=energy_error<=1e-5,trace=trace_error<=1e-10 and linear_error<=1e-10 and trace_res<=1e-10,baryon=abs(b)<=1e-12,charge=abs(q)<=1e-12,age=age_fraction<=.01)
    return dict(qualified=all(gates.values()),gates=gates,iterations=i+1,trace_mass=math.fsum(x[s] for s in TRACE),trace_fractions={s:x[s] for s in TRACE},ye=ye,weak_max_abs_exponent=max(map(abs,exponents.values())),longest_destruction_age_fraction=age_fraction,rate_relative=rate_error,flux_relative=flux_error,rhs_net_relative=rhs_net_error,rhs_term_relative=rhs_term_error,energy_relative=energy_error,trace_fixed_point_relative=trace_error,trace_matrix_relative=linear_error,trace_flux_residual=trace_res,baryon_residual=b,charge_residual=q,gross=independent[0],neutrino=independent[1],heat=independent[2],pp=independent[3],cno=independent[4])


def inventory(profile,definition):
    lines=authenticated(profile,PROFILE_SHA).decode().splitlines()
    authenticated(definition,DEFINITION_SHA)
    header=dict(zip(lines[1].split(),lines[2].split()))
    if header['version_number']!='"r24.08.1"' or header['num_zones']!='777':raise ValueError('profile metadata drift')
    a=np.genfromtxt(profile,names=True,skip_header=5)
    if not np.array_equal(a['zone'],np.arange(1,778)):raise ValueError('profile zone drift')
    t=10**a['logT'];r=10**a['logRho'];dm=10**a['logdq']*float(header['star_mass'])*float(header['msun'])
    admitted=(t>=5e6)&(t<=4e7)&(r>=1)&(r<=200)
    selected=a['zone'][admitted].astype(int)
    if sha256(','.join(map(str,selected)).encode()).hexdigest()!=ZONE_SHA or not np.array_equal(selected,np.arange(607,778)):raise ValueError('frozen hot zone selection drift')
    return a,t,r,dm,admitted,header


def integrate(rows,mask,dm,name):
    return math.fsum(float(r[name])*float(m) for r,m,keep in zip(rows,dm,mask) if keep)


def archive_compare(records,archive,dm,field):
    # Always use exact same candidate-evaluated source-supported zone subset.
    indices=np.array([r['zone']-1 for r in records],dtype=int)
    predicted=[r[field] for r in records];actual=[float(archive[j]['eps_nuc' if field=='heat' else field]) for j in indices]
    weighted=math.fsum(p*float(dm[j]) for p,j in zip(predicted,indices))
    ref=math.fsum(a*float(dm[j]) for a,j in zip(actual,indices))
    relative_values=[p/a-1 for p,a in zip(predicted,actual) if a!=0]
    return dict(count=len(records),predicted_integral=weighted,archive_integral=ref,integrated_signed_relative=weighted/ref-1 if ref!=0 else None,local_signed_relative=[min(relative_values),max(relative_values)] if relative_values else None,zero_archive_count=sum(a==0 for a in actual))


def run(profile,definition,rate,massfile,h5,report):
    rows,t,r,dm,admitted,meta=inventory(profile,definition)
    reactions,nuclides,mass,coeff=raw_network(rate,massfile)
    scope=dict(admitted_zones=list(map(int,rows['zone'][admitted])),excluded_zones=list(map(int,rows['zone'][~admitted])),archived_heat_all=integrate(rows,np.ones(777,dtype=bool),dm,'eps_nuc'),archived_heat_admitted=integrate(rows,admitted,dm,'eps_nuc'),archived_heat_excluded=integrate(rows,~admitted,dm,'eps_nuc'))
    scope['archive_excluded_heat_fraction']=scope['archived_heat_excluded']/scope['archived_heat_all']
    age=float(meta['star_age'])*SECONDS_PER_YEAR
    source_categories={}
    for cat in CATS:source_categories[cat]=integrate(rows,np.ones(777,dtype=bool),dm,cat)
    categories=[]
    for j,row in enumerate(rows):
        total=math.fsum(float(row[k]) for k in CATS)
        categories.append(dict(zone=j+1,category_sum=total,eps_nuc=float(row['eps_nuc']),signed_difference=total-float(row['eps_nuc'])))
    scope['archive_category_integrals']=source_categories
    scope['archive_category_sum_relative']=math.fsum(source_categories.values())/scope['archived_heat_all']-1
    scope['archive_category_local_diff']=categories
    results={route:{a:[] for a in ALLOCATIONS} for route in ROUTES}
    with tempfile.TemporaryDirectory() as directory:
        candidate,table=source_table(h5,directory)
        for j in np.flatnonzero(admitted):
            row=rows[j];parent={p:float(row[q]) for p,q in zip(PARENTS,ARCHIVE)}
            if min(parent.values())<0 or abs(math.fsum(parent.values())-1)>2e-12:raise ValueError('invalid measured composition')
            # Recreate original composition charge and distinguish modified traces.
            ye=math.fsum(parent[s]*nuclides[s][1]/nuclides[s][0] for s in parent)
            if abs(ye-float(row['ye']))>2e-12:raise ValueError('measured charge source mismatch')
            rates=rates_decimal(coeff,float(t[j]))
            for route in ROUTES:
                for a in ALLOCATIONS:
                    try:out=one_state(parent,float(r[j]),float(t[j]),age,reactions,nuclides,mass,rates,route,a,table,candidate)
                    except (ValueError,h.BurningError,OverflowError,FloatingPointError,np.linalg.LinAlgError) as exc:out=dict(qualified=False,rejection=str(exc))
                    out.update(zone=int(j+1),temperature=float(t[j]),density=float(r[j]),archive_eps_nuc=float(row['eps_nuc']),archive_pp=float(row['pp']),archive_cno=float(row['cno']))
                    results[route][a].append(out)
    summary={}
    for route,by_alloc in results.items():
        summary[route]={}
        for a,records in by_alloc.items():
            simulated=[rec for rec in records if 'heat' in rec];qualified=[rec for rec in simulated if rec['qualified']]
            summary[route][a]=dict(evaluated_count=len(simulated),qualified_count=len(qualified),rejected=dict(Counter(rec['rejection'] for rec in records if 'rejection' in rec)),failed_gates=dict(Counter(k for rec in simulated for k,v in rec['gates'].items() if not v)),archive_comparison_all_evaluated={k:archive_compare(simulated,rows,dm,k) for k in ('pp','cno','heat')},archive_comparison_qualified_only={k:archive_compare(qualified,rows,dm,k) for k in ('pp','cno','heat')})
        pairs=[(a,b) for a,b in zip(by_alloc['proportional'],by_alloc['proton_only']) if 'heat' in a and 'heat' in b]
        if not all(a['zone']==b['zone'] for a,b in pairs):raise ValueError('allocation pairing mismatch')
        summary[route]['allocation_sensitivity']=[dict(zone=a['zone'],heat_relative=relative(a['heat'],b['heat'],1e-20),qualified=relative(a['heat'],b['heat'],1e-20)<=.01) for a,b in pairs]
    result=dict(scope='conditional frozen trace steady-state diagnostics only; old category energy partition and actual historical omitted isotopes unknown',profile_sha256=PROFILE_SHA,category_source_sha256=DEFINITION_SHA,rates_sha256=RATE_SHA,manifest_sha256=MANIFEST_SHA,masses_sha256=MASS_SHA,s13_sha256=H5_SHA,zone_sha256=ZONE_SHA,age_seconds=age,inventory=scope,summary=summary,results=results)
    Path(report).write_text(json.dumps(result,indent=2,sort_keys=True,allow_nan=False,default=scalar)+'\n')
    print(json.dumps(dict(summary=summary,admitted=len(scope['admitted_zones']),excluded_heat_fraction=scope['archive_excluded_heat_fraction']),indent=2,default=scalar))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ('profile','definition','rate','massfile','h5','report'):p.add_argument('--'+k,required=True)
    run(**vars(p.parse_args()))
