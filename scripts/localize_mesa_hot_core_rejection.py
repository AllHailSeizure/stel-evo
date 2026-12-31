"""Observational first rejected-state reasons; no fallback/altered trace iteration."""
import argparse
from hashlib import sha256
import json
import math
from pathlib import Path
import tempfile
import numpy as np
from verify_mesa_hot_core_burning import (
    authenticated, inventory,raw_network,source_table,rates_decimal,allocate,
    independent_lambdas,explicit_balance,linear_balance,relative,
    PARENTS,ARCHIVE,TRACE,ALLOCATIONS,SECONDS_PER_YEAR,
)

ORIGINAL_SHA='fca3450688671ccbf8669a8719da30fcb90f0f08f091919ef5644ffc7845d953'


def run(profile,definition,rate,massfile,h5,original,report):
    previous=json.loads(authenticated(original,ORIGINAL_SHA))
    rows,t,r,dm,admitted,meta=inventory(profile,definition)
    reactions,nuclides,mass,coef=raw_network(rate,massfile)
    age=float(meta['star_age'])*SECONDS_PER_YEAR
    entries=[]
    with tempfile.TemporaryDirectory() as directory:
        _,table=source_table(h5,directory)
        for i,j in enumerate(np.flatnonzero(admitted)):
            parent={p:float(rows[j][q]) for p,q in zip(PARENTS,ARCHIVE)}
            rates=rates_decimal(coef,float(t[j]));out=dict(zone=int(j+1),routes={})
            for route in ('bare','bare_s13'):
                # Both funding modes have exactly the same original zero-trace
                # input; compute only the first proposed affine solution, not
                # an allowed candidate state and not a new fixed point.
                x=allocate(parent,dict.fromkeys(TRACE,0.),'proportional',nuclides)
                if x!=allocate(parent,dict.fromkeys(TRACE,0.),'proton_only',nuclides):raise ValueError('initial allocation mismatch')
                y,l,ye,exponents=independent_lambdas(x,nuclides,reactions,rates,float(r[j]),float(t[j]),route,table)
                proposed,destroy=explicit_balance(y,l)
                linear=linear_balance(y,l,reactions)
                values={s:nuclides[s][0]*proposed[s] for s in TRACE}
                total=math.fsum(values.values())
                if total<=1e-3:raise ValueError('first trace mass is not original rejection; cannot localize')
                for a in ALLOCATIONS:
                    old=previous['results'][route][a][i]
                    if old['zone']!=j+1 or old['rejection']!='trace mass above frozen 1e-3 cap':raise ValueError('original result mismatch')
                    try:allocate(parent,proposed,a,nuclides)
                    except ValueError as exc:
                        if str(exc)!=old['rejection']:raise
                    else:raise ValueError('original rejection did not reproduce')
                record=dict(first_proposed_mass=total,trace_mass_by_species=values,largest_trace=max(values,key=values.get),independent_matrix_relative=max(relative(proposed[s],linear[s],1e-30) for s in TRACE),destruction_time_over_age={s:1/(destroy[s]*age) for s in TRACE})
                out['routes'][route]=record
                if route=='bare_s13':
                    largest=max(exponents,key=lambda k:abs(exponents[k]));out['largest_weak_pair']=largest;out['largest_weak_exponent']=exponents[largest]
                    out['weak_rejected_pairs']={k:v for k,v in exponents.items() if abs(v)>.2}
                    if abs(exponents[largest])<=.2:raise ValueError('old weak source gate did not reject')
                    for a in ALLOCATIONS:
                        old=previous['results']['weak_s13'][a][i]
                        if old['zone']!=j+1 or old['rejection']!='weak Debye exponent exceeds 0.2 for reachable graph':raise ValueError('original weak result mismatch')
                        try:independent_lambdas(x,nuclides,reactions,rates,float(r[j]),float(t[j]),'weak_s13',table)
                        except ValueError as exc:
                            if str(exc)!=old['rejection']:raise
                        else:raise ValueError('source weak cap did not reproduce')
            entries.append(out)
    summary={}
    for route in ('bare','bare_s13'):
        q=[a['routes'][route] for a in entries]
        summary[route]=dict(first_mass_minmax=[min(a['first_proposed_mass'] for a in q),max(a['first_proposed_mass'] for a in q)],maximum_independent_matrix_relative=max(a['independent_matrix_relative'] for a in q),largest_trace_counts={s:sum(a['largest_trace']==s for a in q) for s in TRACE},each_trace_mass_minmax={s:[min(a['trace_mass_by_species'][s] for a in q),max(a['trace_mass_by_species'][s] for a in q)] for s in TRACE},longest_destruction_age_fraction=max(max(a['destruction_time_over_age'].values()) for a in q))
    summary['weak']=dict(largest_abs_exponent_minmax=[min(abs(a['largest_weak_exponent']) for a in entries),max(abs(a['largest_weak_exponent']) for a in entries)],rejected_pair_counts={r['id']:sum(r['id'] in a['weak_rejected_pairs'] for a in entries) for r in reactions})
    result=dict(original_sha256=ORIGINAL_SHA,original_all_six_rejections_reproduced=True,scope='invalid first trace proposal only; no candidate heat, no inferred abundance',records=entries,summary=summary)
    Path(report).write_text(json.dumps(result,sort_keys=True,indent=2,allow_nan=False)+'\n')
    print(json.dumps(summary,sort_keys=True,indent=2))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ('profile','definition','rate','massfile','h5','original','report'):p.add_argument('--'+k,required=True)
    run(**vars(p.parse_args()))
