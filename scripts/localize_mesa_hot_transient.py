"""Signed arithmetic diagnostics of preserved rejected endpoint states."""
import argparse
from decimal import Decimal,localcontext
from fractions import Fraction
import json
import math
from pathlib import Path
import tempfile
import numpy as np
from stel_evo import hydrogen as h
from verify_mesa_hot_core_burning import (authenticated,inventory,raw_network,source_table,rates_decimal,relative,PARENTS,ARCHIVE)
from verify_mesa_hot_transient import (Reference,composition,scalar,Y_FLOOR,EXTENT_FLOOR)

ORIGINAL_SHA='9622b6792ebd0dab54bb40c60cdedf0125dc2e22cff51764c9bf190e2a94a3e2'


def signed_sum(terms):
    # Exact decimal representations of binary64 constituent terms. Independent
    # of the original matrix multiplication; no revised gate.
    with localcontext() as ctx:
        ctx.prec=1200
        total=sum(Decimal.from_float(float(v)) for v in terms)
    exact=float(sum(Fraction(float(v)) for v in terms))
    if float(total)!=exact:raise ValueError("Decimal vs exact rational one-round sum mismatch")
    return exact


def run(profile,definition,rate,massfile,h5,original,report):
    previous=json.loads(authenticated(original,ORIGINAL_SHA))
    rows,t,d,_,_,_=inventory(profile,definition)
    reactions,nuclides,mass,coef=raw_network(rate,massfile)
    records=[];comparisons=[]
    with tempfile.TemporaryDirectory() as directory:
        candidate,table=source_table(h5,directory)
        for route,qq in previous['results'].items():
            for k,items in qq.items():
                for a in items:
                    if 'transient' not in a:continue
                    j=a['zone']-1;parent={s:float(rows[j][v]) for s,v in zip(PARENTS,ARCHIVE)}
                    x=composition(parent,float(k));rates=rates_decimal(coef,float(t[j]))
                    ref=Reference(reactions,nuclides,mass,rates,float(d[j]),float(t[j]),route,table,x);ref.candidate=candidate
                    for name,old in a['transient']['methods'].items():
                        y=np.array(old['endpoint_Y']);ext=np.array(old['extents'])
                        endpoint={s:float(v*m) for s,v,m in zip(ref.species,y,ref.a)};endpoint.update(ref.spectators)
                        repeated=ref.local(endpoint)
                        if repeated!=old['endpoint_local']:raise ValueError('old local endpoint diagnostic did not repeat')
                        old_audit=ref.audit(y,ext);before=old['audit']
                        for key,value in old_audit.items():
                            if key=='gates' or key=='qualified':continue
                            if value!=before[key]:raise ValueError('old integration ledger did not repeat')
                        state=h.evaluate(ref.rho,ref.T,ref.abundance(endpoint),screening='none',be7_capture=candidate if route=='bare_s13' else None)
                        source_flux,*_=ref.flux(y);source_rhs=ref.S@source_flux
                        # Repeat original endpoint uses reconstructed X then X/A;
                        # recreate that exact numerical coordinate before judging.
                        reconstructed_y=np.array([endpoint[s]/m for s,m in zip(ref.species,ref.a)])
                        source_flux,*_=ref.flux(reconstructed_y);source_rhs=ref.S@source_flux
                        errors=[relative(v,w,1e-40) for v,w in zip(state.dydt,source_rhs)]
                        if max(errors)!=repeated['rhs']:raise ValueError('old literal net RHS scale mismatch')
                        species=[]
                        for n,refrow,candidate_rhs,independent_rhs in zip(ref.species,ref.S,state.dydt,source_rhs):
                            candidate_terms=refrow*state.flux;source_terms=refrow*source_flux
                            cp=signed_sum(candidate_terms);sp=signed_sum(source_terms)
                            cf=math.fsum(candidate_terms);sf=math.fsum(source_terms)
                            scale=max(math.fsum(map(abs,source_terms)),1e-40)
                            species.append(dict(species=n,candidate_matrix=float(candidate_rhs),source_matrix=float(independent_rhs),candidate_signed_decimal=cp,source_signed_decimal=sp,candidate_fsum=cf,source_fsum=sf,fsum_exact_relative=max(abs(cf-cp),abs(sf-sp))/scale,source_absolute_terms=scale,net_relative=relative(candidate_rhs,independent_rhs,1e-40),term_scaled_signed_difference=abs(cp-sp)/scale))
                        worst=max(species,key=lambda q:q['net_relative'])
                        delta=y-ref.y0;expected=ref.S@ext
                        stoich=[relative(v,w,Y_FLOOR) for v,w in zip(delta,expected)]
                        si=int(np.argmax(stoich))
                        records.append(dict(route=route,initial_O17=float(k),zone=j+1,method=name,first_gate_reproduced=True,biggest_net_rhs=worst,species=species,maximum_term_scaled_signed_difference=max(v['term_scaled_signed_difference'] for v in species),stoichiometry=dict(species=ref.species[si],change=float(delta[si]),expected=float(expected[si]),absolute_error=float(abs(delta[si]-expected[si])),relative=stoich[si])))
                    for first,second in (('bdf','radau'),('bdf','bdf_half')):
                        methods=a['transient']['methods'];v=np.array(methods[first]['extents']);w=np.array(methods[second]['extents'])
                        er=[relative(p,q,EXTENT_FLOOR) for p,q in zip(v,w)]
                        idx=int(np.argmax(er))
                        if max(er)!=a['transient']['comparisons'][first+'_'+second]['errors']['extent']:raise ValueError('old extent comparison mismatch')
                        comparisons.append(dict(route=route,initial_O17=float(k),zone=j+1,methods=first+'_'+second,reaction=reactions[idx]['id'],first=float(v[idx]),second=float(w[idx]),absolute_error=float(abs(v[idx]-w[idx])),relative=er[idx]))
    result=dict(scope='observations on existing rejected outputs only; no new dynamic run or retroactive gate',original_sha256=ORIGINAL_SHA,records=records,comparisons=comparisons)
    Path(report).write_text(json.dumps(result,sort_keys=True,indent=2,allow_nan=False,default=scalar)+'\n')
    print('reproduced',len(records),'endpoint records and',len(comparisons),'comparison records')


if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ('profile','definition','rate','massfile','h5','original','report'):p.add_argument('--'+k,required=True)
    run(**vars(p.parse_args()))
