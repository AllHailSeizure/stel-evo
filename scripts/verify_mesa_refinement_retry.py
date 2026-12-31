"""Mirror frozen tripled BVP with feasible centered differences, no physical model change."""
import argparse,json,math,warnings
from pathlib import Path
import numpy as np
from scipy.sparse.linalg import spsolve,MatrixRankWarning
from verify_mesa_builder_constraints import authenticate
from verify_mesa_interior_cache import Cell,FastConductivity,ZONES
from verify_mesa_interior_bvp import CACHE_SHA,PROOF_SHA,PROFILE_SHA,Mesh,fixed_boundary,refined_seed,Solver,physical_residual,colored_jacobian,final_audit,RESID,MESH_GATE,MAX_ITER,MAX_EVAL,MIN_STEP
from verify_mesa_refinement_localization import verify_local,monotonic_margins,local_caps,ORIGINAL_SHA
DIAGNOSTIC_SHA='e76d95a89cbf53850699902e6ad695235992f0abfa82797ddb615dad8f99b7ad'
SELECTED=((0,2),(0,5),(1,6),(1,3),(2,2),(2,5));JAC_GATE=1e-3


def scaled(a,b):return float(np.max(abs(a-b)/np.maximum(1.,abs(b))))


def audited_jacobian(fun,y,h,N,selected,trail=None):
    checks=[] if trail is None else trail
    try:J=colored_jacobian(fun,y,h,N)
    except (ValueError,RuntimeError,OverflowError,FloatingPointError) as exc:raise type(exc)(f'capped colored derivative rejected: {exc}') from exc
    for f,i in selected:
        col=f*N+i;step=float(h[col]);half=step/2
        if half<MIN_STEP:raise ValueError(f'independent h/2 audit below frozen original derivative floor, column {col}')
        def single(s):
            plus=y.copy();minus=y.copy();plus[col]+=s;minus[col]-=s
            return (fun(plus)-fun(minus))/(2*s)
        try:d=single(step);dh=single(half)
        except (ValueError,RuntimeError,OverflowError,FloatingPointError) as exc:raise type(exc)(f'fixed independent column {col} derivative rejected: {exc}') from exc
        c=J[:,col].toarray().ravel();a=scaled(c,d);b=scaled(d,dh);p=scaled(c,dh)
        checks.append(dict(field=f,cell=i,column=col,h=step,half=half,colored_uncolored=a,uncolored_half=b,colored_half=p,qualified=max(a,b,p)<=JAC_GATE))
    return J,checks


class FeasibleSolver(Solver):
    def steps(self,y):
        h=super().steps(y);base=self.states(y);m=monotonic_margins(y[2*self.mesh.N:],base,self.boundary)
        if any(np.any(v<=0) for v in m.values()):raise ValueError('invalid physical base for analytically capped centered derivative')
        cap=local_caps(m,base,h,self.mesh.N)
        if np.any(cap<MIN_STEP):raise ValueError('analytical monotone-margin cap violates frozen derivative floor')
        return cap
    def retry(self,y):
        if self.mesh.N!=2262:raise ValueError('retry must use original tripled 2262 cells')
        history=[];failed=[];audits=[];status='unqualified';reason=None;res=None
        try:
            res=self.evaluate(y);history.append(dict(iteration=0,max_residual=float(max(abs(res))),L2=float(np.linalg.norm(res)),evaluations=self.eval_count));print('retry initial',history[-1],flush=True)
            for i in range(1,MAX_ITER+1):
                if max(abs(res))<=RESID:status='residual converged';break
                cap=self.steps(y);original=super().steps(y);changes=dict(q=int(np.sum(cap[:self.mesh.N]<original[:self.mesh.N])),t=int(np.sum(cap[self.mesh.N:2*self.mesh.N]<original[self.mesh.N:2*self.mesh.N])),logV=int(np.sum(cap[2*self.mesh.N:]<original[2*self.mesh.N:])),minimum=float(min(cap)),maximum=float(max(cap)))
                audit_entry=dict(iteration=i,step_changes=changes,checks=[]);audits.append(audit_entry)
                try:J,check=audited_jacobian(self.evaluate,y,cap,self.mesh.N,SELECTED,trail=audit_entry['checks'])
                except (ValueError,RuntimeError,OverflowError,FloatingPointError) as exc:audit_entry.update(rejection=str(exc),evaluations=self.eval_count);raise
                audit_entry['evaluations']=self.eval_count;print('retry derivative audit',i,'max',max(max(q['colored_uncolored'],q['uncolored_half'],q['colored_half']) for q in check),'eval',self.eval_count,flush=True)
                if not all(q['qualified'] for q in check):raise ValueError('independent fixed-column Jacobian parity below required accuracy')
                with warnings.catch_warnings():
                    warnings.simplefilter('error',MatrixRankWarning);d=spsolve(J,-res)
                if not np.isfinite(d).all():raise ValueError('nonfinite sparse Newton step')
                norm=np.linalg.norm(res);accepted=False
                for p in range(11):
                    alpha=2.**(-p);trial=y+alpha*d
                    try:r=self.evaluate(trial)
                    except (ValueError,OverflowError,FloatingPointError) as exc:failed.append(dict(iteration=i,alpha=alpha,reason=str(exc)));continue
                    if np.linalg.norm(r)<=(1-1e-4*alpha)*norm:
                        y=trial;res=r;accepted=True;history.append(dict(iteration=i,alpha=alpha,max_residual=float(max(abs(res))),L2=float(np.linalg.norm(res)),evaluations=self.eval_count));print('retry accepted',history[-1],flush=True);break
                    failed.append(dict(iteration=i,alpha=alpha,reason='physical residual L2 did not meet Armijo'))
                if not accepted:raise ValueError('frozen physical line search rejected every step')
            if res is not None and max(abs(res))<=RESID:status='residual converged'
            if status!='residual converged':reason='frozen accepted-iteration cap'
        except (ValueError,RuntimeError,OverflowError,FloatingPointError,MatrixRankWarning) as exc:reason=str(exc)
        return dict(status=status,reason=reason,history=history,rejected_trials=failed,derivative_audits=audits,evaluations=self.eval_count,qualified=bool(status=='residual converged' and reason is None)),y


def run(old,profile,cachefile,proof,original,diagnostic,original_replay,diagnostic_replay,report):
    original=authenticate(original,ORIGINAL_SHA);diagnostic=authenticate(diagnostic,DIAGNOSTIC_SHA)
    verify_local(old,profile,cachefile,proof,original,original_replay,diagnostic_replay);authenticate(diagnostic_replay,DIAGNOSTIC_SHA)
    p=json.loads(original.read_text());d=json.loads(diagnostic.read_text());r=p['runs'][1];co=r['coarse'];ref=r['refined']
    if p['qualified'] or not co['qualified'] or ref['qualified'] or d['first_invalid']!=6 or d['qualified'] or d['invalid_count']!=4:raise ValueError('original negative baseline changed')
    c=json.loads(authenticate(cachefile,CACHE_SHA).read_text());pr=json.loads(authenticate(proof,PROOF_SHA).read_text());cond=FastConductivity(old/'kap/preprocessor/condtabl.d');cells={z['case']['zone']:Cell(z['case'],z['arrays'],c['opacity_t_axis'],cond) for z in c['cells']}
    if set(cells)!=set(ZONES) or not pr['qualified']:raise ValueError('required approved exact source cache unavailable')
    q=authenticate(profile,PROFILE_SHA);ls=q.read_text().splitlines();header=dict(zip(ls[1].split(),ls[2].split()));rows=np.genfromtxt(q,names=True,skip_header=5);ms=float(header['msun']);mstar=ms*float(header['star_mass']);coarse=Mesh(rows,ms,mstar,1);fine=Mesh(rows,ms,mstar,3);bc=fixed_boundary(cells[24],coarse.Pout,coarse.Tout);state=co['state'];original_y=np.r_[state['q'],state['t'],state['logV']];start=refined_seed(coarse,original_y,fine,bc)
    solver=FeasibleSolver(fine,cells,bc);out=dict(scope='conditional archive-initialized tripled mirror retry with feasible centered differences only; no independent initialization or complete star',original_sha256=ORIGINAL_SHA,diagnostic_sha256=DIAGNOSTIC_SHA,original_overall_qualified=False,original_independent_seed_rejections=751,original_coarse_qualified=True,original_refinement_rejected=True,original_refined=ref,frozen_selected_columns=SELECTED,jacobian_parity_gate=JAC_GATE,source_cache_sha256=CACHE_SHA,source_proof_sha256=PROOF_SHA)
    rr,y=solver.retry(start);out['retry']=rr
    if not rr['history'] or rr['history'][0]!=ref['history'][0]:raise ValueError('same original refined physical initial state not reproduced')
    progress=report.with_suffix('.progress.json');progress.write_text(json.dumps(out,indent=2,sort_keys=True,allow_nan=False)+'\n')
    if rr['qualified']:
        try:
            print('retry independent final audit',flush=True);a,s=final_audit(solver,y);rr.update(independent=a,state=s,qualified=bool(a['qualified']))
            if a['qualified']:
                diff={k:float(np.max(abs(np.asarray(s['common'][k])/np.asarray(state['common'][k])-1))) for k in state['common']};rr['mesh_relative']=diff;rr['mesh_qualified']=bool(max(diff.values())<=MESH_GATE)
        except (ValueError,RuntimeError,OverflowError,FloatingPointError) as e:rr.update(independent_rejection=str(e),qualified=False)
    out['conditional_archive_mesh_qualified']=bool(rr['qualified'] and rr.get('mesh_qualified',False));out['independent_initialization_qualified']=False;out['qualified']=False
    report.write_text(json.dumps(out,indent=2,sort_keys=True,allow_nan=False)+'\n')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for n in ('old','profile','cachefile','proof','original','diagnostic','original_replay','diagnostic_replay','report'):p.add_argument('--'+n.replace('_','-'),dest=n,type=Path,required=True)
    run(**vars(p.parse_args()))
