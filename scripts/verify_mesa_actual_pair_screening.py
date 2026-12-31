"""Actual input positive-ion-pair source diagnostics; never a burning route."""
import argparse
from collections import Counter
from dataclasses import asdict
import json
import math
from pathlib import Path
import subprocess
import tempfile
import numpy as np

from stel_evo.hydrogen import Abundances,SpectatorIsotope
from stel_evo.screening_reference import mesa_2007_factor,mixed_pair_reference
from stel_evo.coulomb_reference import evaluate_hot_coulomb,positive_pair_chemical_screen
from verify_mesa_hot_core_burning import (authenticated,inventory,raw_network,PARENTS,ARCHIVE,scalar)
from verify_mesa_hot_transient import ZONES
from verify_screening_reference import compile_run,numerical_derivative,COMMIT,SOURCES
from verify_pc_eos_reference import (compile_drivers,excess_state,pair_h,react,inventory as pc_inventory,SOURCE_SHA256)

TRANSIENT_SHA='9622b6792ebd0dab54bb40c60cdedf0125dc2e22cff51764c9bf190e2a94a3e2'
LOCALIZATION_SHA='dd314cb3a1a7609812a818bcb52bb9cbabd7ca71f3745bdadc41b65c9250935e'
STATIONARY_SHA='fca3450688671ccbf8669a8719da30fcb90f0f08f091919ef5644ffc7845d953'
PAIRS=(('pp_entrance','p','p'),('he3he3','he3','he3'),('he3he4','he3','he4'),('c12p','p','c12'),('n14p','p','n14'),('o16p','p','o16'))


def measured(x,n,m):
    comp=Abundances.from_mass_fractions({k:x[k] for k in PARENTS if k not in ('ne20','mg24')},spectators=tuple(SpectatorIsotope(k,*n[k],float(m[n[k]]),x[k],'AME2020 exact') for k in ('ne20','mg24')))
    y={(n[k][1],n[k][0]):float(v/n[k][0]) for k,v in x.items() if v>0}
    ni,ye=pc_inventory(y)
    return comp,y,1/ni,ye/ni,ye


def fixed_steps(y,p1,p2):
    count=Counter((p1,p2))
    if any(y.get(p,0)<=0 for p in count):raise ValueError('positive pair reactant absent')
    h=min(1e-7,min(y[p]/c for p,c in count.items())/16)
    if h/2<1e-9:raise ValueError('pair stencil below frozen minimum step')
    return (h/2,h,2*h)


def native_pc(root,r,t,comp,y,p1,p2,base):
    steps=fixed_steps(y,p1,p2)
    # Verify all actual perturbations, including virtual compounds. Native
    # wrapper rechecks unchanged baryon/electron counts independently.
    for step in steps:
        for j in range(5):react(y,p1,p2,j*step)
    src=[pair_h(root/'excess',r,t,y,p1,p2,step) for step in steps]
    cand=[positive_pair_chemical_screen(r,t,comp,pair1=p1,pair2=p2,step=step) for step in steps]
    sh=src[0];ch=cand[0]
    factor=math.expm1(ch-sh)
    source_variation=max(abs(v-sh) for v in src)
    candidate_variation=max(abs(v-ch) for v in cand)
    f_relative=base['candidate_excess']/base['native_excess']-1
    gates=dict(factor=abs(factor)<=1e-4,h=abs(ch-sh)<=1e-4,source_step=source_variation<=1e-7,candidate_step=candidate_variation<=1e-6,excess=abs(f_relative)<=1e-3)
    return dict(qualified=all(gates.values()),gates=gates,steps=steps,native_h=src,candidate_h=cand,
                factor_relative=factor,h_difference=ch-sh,source_step_variation=source_variation,
                candidate_step_variation=candidate_variation,base_excess_relative=f_relative)


def run(profile,definition,rate,massfile,stationary,transient,localization,mesa,pc,compiler,compiler_arg,cc,report):
    old=json.loads(authenticated(stationary,STATIONARY_SHA))
    original=json.loads(authenticated(transient,TRANSIENT_SHA))
    loc=json.loads(authenticated(localization,LOCALIZATION_SHA))
    if any(old['summary']['weak_s13'][a]['qualified_count']!=0 for a in ('proportional','proton_only')) or any(s[k]['dynamic_qualified']!=0 for s in original['summary'].values() for k in ('0.0','0.0001','0.001')) or loc['original_sha256']!=TRANSIENT_SHA:raise ValueError('previous physical negatives not authenticated')
    rows,t,d,dm,admitted,meta=inventory(profile,definition)
    _,n,m,_=raw_network(rate,massfile)
    # Existing independent published golden and pure-H source identity.
    controls=[(10**4.5306372623742392,10**7.7110722845770692,4.0312406826287210,2.0156203413143605,2,6,4,12),(100.,15e6,1.,1.,1,1,1,1)]
    states=list(controls);refs=[];records=[];base_inputs={}
    for j in np.flatnonzero(admitted):
        z=int(j+1);row=rows[j];x={s:float(row[q]) for s,q in zip(PARENTS,ARCHIVE)}
        comp,y,abar,zbar,ye=measured(x,n,m)
        if abs(abar-float(row['abar']))>2e-12 or abs(zbar-float(row['zbar']))>2e-12 or abs(ye-float(row['ye']))>2e-12:raise ValueError('recorded composition moments drift')
        rho,T=float(d[j]),float(t[j]);base_inputs[z]=(rho,T,comp,y)
        for label,s1,s2 in PAIRS:
            a1,z1=n[s1];a2,z2=n[s2];state=(rho,T,abar,zbar,z1,z2,a1,a2)
            rec=dict(zone=z,pair=label,pair1=[z1,a1],pair2=[z2,a2],rho=rho,T=T,abar=abar,zbar=zbar,ye=ye)
            records.append(rec)
            if x[s1]<=0 or x[s2]<=0:
                rec['mesa']=dict(qualified=False,rejection='recorded reactant absent')
                rec['composed']=dict(qualified=False,rejection='recorded reactant absent')
                continue
            # Conditional MESA source domain; never request native clamping.
            try:
                candidate=mesa_2007_factor(rho,T,abar,zbar,z1,z2)
                dt=numerical_derivative(lambda tt:mesa_2007_factor(rho,tt,abar,zbar,z1,z2),T)
                dr=numerical_derivative(lambda rr:mesa_2007_factor(rr,T,abar,zbar,z1,z2),rho)
                states.append(state);refs.append((rec,candidate,dt,dr))
            except (ValueError,OverflowError,FloatingPointError) as exc:rec['mesa']=dict(qualified=False,rejection=str(exc))
            try:
                q=mixed_pair_reference(rho,T,comp,z1=z1,a1=a1,z2=z2,a2=a2)
                rec['composed']=dict(qualified=True,**asdict(q))
            except (ValueError,OverflowError,FloatingPointError) as exc:rec['composed']=dict(qualified=False,rejection=str(exc))
    native=compile_run(Path(mesa),compiler,compiler_arg,cc,states)
    golden=np.array([2.3827727933330571,-4.6135154522099626e-8,2.3297997100016832e-5])
    if np.max(abs(native[0]/golden-1))>2e-12 or native[1,0]!=1.:raise ValueError('original golden/pure-H control failed')
    for (rec,cand,dt,dr),v in zip(refs,native[2:],strict=True):
        e=abs(cand/v[0]-1);der=max(abs(dt-v[1])*rec['T'],abs(dr-v[2])*rec['rho'])/v[0]
        rec['mesa']=dict(qualified=bool(e<=2e-12 and der<=2e-8),gates=dict(factor=bool(e<=2e-12),derivative=bool(der<=2e-8)),native_factor=float(v[0]),native_dT=float(v[1]),native_drho=float(v[2]),candidate_factor=cand,factor_relative=e,derivative_dimensionless=der)
        if rec['composed']['qualified']:
            # Unlike source parity, these are distinct physical approximations.
            h=rec['composed']['electron_response_h']
            rec['composed_vs_mesa_factor_relative']=math.exp(h)/float(v[0])-1
    pc_by_zone={}
    with tempfile.TemporaryDirectory(prefix='actual-screening-pc-') as temp:
        root=Path(temp);compile_drivers(root,Path(pc),compiler,compiler_arg,cc)
        for z in ZONES:
            rho,T,comp,y=base_inputs[z]
            try:
                base=dict(native_excess=float(excess_state(root/'excess',rho,T,y)[0]),candidate_excess=evaluate_hot_coulomb(rho,T,comp,radiation=False).excess_free_energy_per_baryon)
            except (ValueError,OverflowError,FloatingPointError,subprocess.CalledProcessError,subprocess.TimeoutExpired) as exc:
                base=dict(rejection=('native source process rejected or timed out' if isinstance(exc,(subprocess.CalledProcessError,subprocess.TimeoutExpired)) else str(exc)))
            pc_by_zone[z]=base
            for rec in (a for a in records if a['zone']==z):
                if 'rejection' in base:rec['pc']=dict(qualified=False,rejection='source base state rejected: '+base['rejection']);continue
                p1=tuple(rec['pair1']);p2=tuple(rec['pair2'])
                try:
                    rec['pc']=native_pc(root,rho,T,comp,y,p1,p2,base)
                    if rec['mesa'].get('qualified') and rec['pc']['qualified']:
                        rec['pc_vs_mesa_factor_relative']=math.exp(rec['pc']['native_h'][0])/rec['mesa']['native_factor']-1
                    if rec['composed'].get('qualified') and rec['pc']['qualified']:
                        rec['pc_vs_composed_factor_relative']=math.exp(rec['pc']['native_h'][0]-rec['composed']['electron_response_h'])-1
                except (ValueError,OverflowError,FloatingPointError,subprocess.CalledProcessError,subprocess.TimeoutExpired) as exc:rec['pc']=dict(qualified=False,rejection=('native source process rejected or timed out' if isinstance(exc,(subprocess.CalledProcessError,subprocess.TimeoutExpired)) else str(exc)))
            print('completed source PC diagnostic zone',z,flush=True)
    summary={}
    for label,_,_ in PAIRS:
        q=[a for a in records if a['pair']==label]
        entry={}
        for model in ('mesa','composed','pc'):
            a=[v[model] for v in q if model in v];qual=[v for v in a if v['qualified']]
            entry[model]=dict(attempted=len(a),qualified=len(qual),rejections=dict(Counter(v['rejection'] for v in a if 'rejection' in v)),failed_gates=dict(Counter(k for v in a for k,b in v.get('gates',{}).items() if not b)))
        for field in ('composed_vs_mesa_factor_relative','pc_vs_mesa_factor_relative','pc_vs_composed_factor_relative'):
            a=[v[field] for v in q if field in v];entry[field]=dict(count=len(a),signed_minmax=[min(a),max(a)] if a else None)
        a=[v['composed'] for v in q if v['composed']['qualified']]
        entry['composed_gamma_minmax']=[min(v['gamma_pair'] for v in a),max(v['gamma_pair'] for v in a)] if a else None
        entry['strong_fit_count']=sum(v['strong_fit_domain'] for v in a)
        summary[label]=entry
    result=dict(scope='actual archived measured composition as conditional positive-pair input only; no historical route or heating',stationary_sha256=STATIONARY_SHA,transient_sha256=TRANSIENT_SHA,localization_sha256=LOCALIZATION_SHA,old_source_lookup='official exact r24.08.1 raw source timed out once; no retry; old routine unavailable',mesa_source_commit=COMMIT,mesa_source_sha256=SOURCES,pc_source_sha256=SOURCE_SHA256,compiler=subprocess.check_output([compiler,'--version'],text=True).splitlines()[0],golden=native[0].tolist(),pure_h_identity=native[1,0],records=records,pc_base_zones=pc_by_zone,summary=summary)
    Path(report).write_text(json.dumps(result,sort_keys=True,indent=2,allow_nan=False,default=scalar)+'\n')
    print(json.dumps(summary,indent=2,default=scalar))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ('profile','definition','rate','massfile','stationary','transient','localization','mesa','pc','compiler','report'):p.add_argument('--'+k,required=True)
    p.add_argument('--compiler-arg',action='append',default=[]);p.add_argument('--cc',default='gcc')
    run(**vars(p.parse_args()))
