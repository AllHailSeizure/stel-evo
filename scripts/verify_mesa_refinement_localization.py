"""Observation-only original finite interior centered derivative rejection."""
import argparse,json,math
from pathlib import Path
import numpy as np
from verify_mesa_builder_constraints import authenticate
from verify_mesa_interior_cache import Cell,FastConductivity,ZONES
from verify_mesa_interior_bvp import verify,CACHE_SHA,PROOF_SHA,PROFILE_SHA,Mesh,fixed_boundary,refined_seed,Solver,physical_residual,MIN_STEP
ORIGINAL_SHA='27c3088c9e5e0bfa29f38e108bea7d8c1777a3de94e77ca27eb083710f187abc'
MARGIN_FRACTION=.1


def monotonic_margins(logV,state,boundary):
    # Signed positive margins required in original residual. Volume uses
    # log ratios, pressure and T include the explicit fixed outer boundary.
    V=np.exp(logV);P=np.r_[state['P'],boundary['P']];T=np.r_[state['T'],boundary['T']]
    return dict(volume=np.log1p(np.diff(V)/V[:-1]),pressure=np.log1p(-np.diff(P)/P[1:]),temperature=np.log1p(-np.diff(T)/T[1:]))


def local_caps(margins,states,h,N):
    cap=h.copy();p=margins['pressure'];t=margins['temperature'];ln10=math.log(10)
    for i in range(N):
        mp=min(float(p[i]),float(p[i-1]) if i else math.inf);mt=min(float(t[i]),float(t[i-1]) if i else math.inf);cr=states['cr'][i];ct=states['ct'][i]
        cap[i]=min(h[i],MARGIN_FRACTION*mp/(ln10*cr));cap[N+i]=min(h[N+i],MARGIN_FRACTION*mp/(ln10*(2*cr+ct)),MARGIN_FRACTION*mt/ln10)
    return cap


def violations(base,trial,mesh,y,perturbed,h,ids):
    N=mesh.N;bad=[];fieldset=set(map(int,ids));fields=('q','t','logV')
    for k,arr in trial.items():
        for i in np.flatnonzero(arr<=0):
            i=int(i);j=i+1;cols=[f*N+u for f in range(3) for u in (i,j) if u<N and f*N+u in fieldset]
            bad.append(dict(field=k,inner_cell=i,outer_cell=j if j<N else None,inner_zone=int(mesh.parent[i]),outer_zone=int(mesh.parent[j]) if j<N else 24,outer_boundary=j==N,face_mass=float(mesh.m[i]),base_log_margin=float(base[k][i]),trial_log_margin=float(arr[i]),perturbed_columns=[dict(field=fields[c//N],cell=c%N,zone=int(mesh.parent[c%N]),base=float(y[c]),trial=float(perturbed[c]),step=float(h[c])) for c in cols]))
    return bad


def verify_local(old,profile,cachefile,proof,original,replay,report):
    original=authenticate(original,ORIGINAL_SHA);verify(old,profile,cachefile,proof,replay);authenticate(replay,ORIGINAL_SHA)
    p=json.loads(original.read_text());r=p['runs'][1];coarse_out=r['coarse'];ref=r['refined']
    if p['qualified'] or not coarse_out['qualified'] or ref['qualified'] or ref['evaluations']!=6 or len(ref['history'])!=1 or len(p['runs'][0]['seed']['seed_source_rejections'])!=751:raise ValueError('original frozen seed/mesh negative changed')
    cache=json.loads(authenticate(cachefile,CACHE_SHA).read_text());proofdata=json.loads(authenticate(proof,PROOF_SHA).read_text())
    if not proofdata['qualified']:raise ValueError('unqualified exact source cache')
    cond=FastConductivity(old/'kap/preprocessor/condtabl.d');cells={c['case']['zone']:Cell(c['case'],c['arrays'],cache['opacity_t_axis'],cond) for c in cache['cells']}
    if set(cells)!=set(ZONES):raise ValueError('wrong cached zones')
    file=authenticate(profile,PROFILE_SHA);lines=file.read_text().splitlines();head=dict(zip(lines[1].split(),lines[2].split()));rows=np.genfromtxt(file,names=True,skip_header=5);ms=float(head['msun']);mstar=float(head['star_mass'])*ms;coarse=Mesh(rows,ms,mstar,1);fine=Mesh(rows,ms,mstar,3);bc=fixed_boundary(cells[24],coarse.Pout,coarse.Tout)
    s=coarse_out['state'];y0=np.r_[s['q'],s['t'],s['logV']];y=refined_seed(coarse,y0,fine,bc);solver=Solver(fine,cells,bc);N=fine.N
    states=solver.states(y);res,_=physical_residual(fine,states,bc,y[2*N:]);base=monotonic_margins(y[2*N:],states,bc)
    baseline=dict(max_residual=float(max(abs(res))),L2=float(np.linalg.norm(res)),minimum_log_margins={k:float(min(v)) for k,v in base.items()})
    if baseline['max_residual']!=ref['history'][0]['max_residual'] or baseline['L2']!=ref['history'][0]['L2'] or any(v<=0 for v in baseline['minimum_log_margins'].values()):raise ValueError('refined starting state changed')
    h=solver.steps(y);trials=[];idx=1
    for f in range(3):
        for parity in range(2):
            ids=np.arange(f*N+parity,(f+1)*N,2)
            for sign in (1,-1):
                idx+=1;z=y.copy();z[ids]+=sign*h[ids];o=dict(evaluation_index=idx,field=('q','t','logV')[f],parity=parity,sign=sign,original_step_min=float(min(h[ids])),original_step_max=float(max(h[ids])))
                try:
                    st=solver.states(z);mar=monotonic_margins(z[2*N:],st,bc);bad=violations(base,mar,fine,y,z,h,ids);o.update(violations=bad,minimum_log_margins={k:float(min(v)) for k,v in mar.items()})
                    try:rr,_=physical_residual(fine,st,bc,z[2*N:]);o.update(physical_valid=True,max_residual=float(max(abs(rr))))
                    except (ValueError,OverflowError,FloatingPointError) as exc:o.update(physical_valid=False,reason=str(exc))
                except (ValueError,OverflowError,FloatingPointError) as exc:o.update(physical_valid=False,source_rejection=str(exc),reason=str(exc))
                trials.append(o)
    invalid=[t for t in trials if not t['physical_valid']]
    if not invalid or invalid[0]['evaluation_index']!=ref['evaluations'] or invalid[0]['reason']!=ref['reason']:raise ValueError('first original derivative rejection not reproduced')
    cap=local_caps(base,states,h,N);calc={}
    for f,name in enumerate(('q','t','logV')):
        i=slice(f*N,(f+1)*N);calc[name]=dict(original_min=float(min(h[i])),original_max=float(max(h[i])),linearized_cap_min=float(min(cap[i])),linearized_cap_max=float(max(cap[i])),count_reduced=int(np.sum(cap[i]<h[i])),below_original_floor=int(np.sum(cap[i]<MIN_STEP)))
    o=dict(scope='observational replay of original fixed-base centered trials only; no changed derivative or refinement solve',original_sha256=ORIGINAL_SHA,original_overall_qualified=False,original_independent_seed_rejections=751,original_coarse_qualified=True,original_refinement_rejected=True,baseline=baseline,trials=trials,first_invalid=invalid[0]['evaluation_index'],invalid_count=len(invalid),prospective_linearized_margin_fraction=MARGIN_FRACTION,prospective_caps_not_executed=calc,qualified=False)
    report.write_text(json.dumps(o,indent=2,sort_keys=True,allow_nan=False)+'\n')

if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    for n in ('old','profile','cachefile','proof','original','replay','report'):a.add_argument('--'+n.replace('_','-'),dest=n,type=Path,required=True)
    verify_local(**vars(a.parse_args()))
