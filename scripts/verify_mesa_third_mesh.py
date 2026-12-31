"""Third fixed spatial level, preserving original independent-seed and 1→3 failures."""
import argparse,json,math,warnings
from pathlib import Path
import numpy as np
from scipy.sparse.linalg import spsolve,MatrixRankWarning
from verify_mesa_builder_constraints import authenticate
from verify_mesa_interior_cache import Cell,FastConductivity,ZONES
from verify_mesa_interior_bvp import CACHE_SHA,PROOF_SHA,PROFILE_SHA,Mesh,fixed_boundary,refined_seed,Solver,physical_residual,final_audit,cumsum_exact,RESID,MESH_GATE,MAX_ITER,MAX_EVAL,MASS_GATE
from verify_mesa_refinement_localization import ORIGINAL_SHA
from verify_mesa_refinement_retry import DIAGNOSTIC_SHA,FeasibleSolver,audited_jacobian,JAC_GATE
RETRY_SHA='c55ab5a17a5c3914d3b29aa5789fa223357385cad4055029318d5c1c09b6afc2'
SELECTED9=((0,7),(0,16),(1,19),(1,10),(2,8),(2,17))


def split_three(dm,heat,parent):
    dm=np.repeat(np.asarray(dm)/3.,3);heat=np.repeat(np.asarray(heat),3);parent=np.repeat(np.asarray(parent),3);m=cumsum_exact(dm);mid=m-.5*dm;L=cumsum_exact(dm*heat);return dm,heat,parent,m,mid,L


class Mesh9:
    def __init__(self,base):
        self.nsub=9;self.rows=base.rows;self.ms=base.ms;self.mstar=base.mstar;self.parent=base.parent
        self.dm,self.heating,self.parent,self.m,self.mmid,self.L=split_three(base.dm,base.heating,base.parent);self.N=len(self.dm)
        self.mout=float(self.m[-1]);self.recorded_boundary_mass=base.recorded_boundary_mass;self.boundary_mass_relative=self.mout/self.recorded_boundary_mass-1
        self.Pout=base.Pout;self.Tout=base.Tout;self.w=self.dm[1:]/(self.dm[:-1]+self.dm[1:]);self.dmm=np.r_[.5*(self.dm[:-1]+self.dm[1:]),.5*self.dm[-1]]
        self.common_centers=np.arange(4,self.N,9);self.common_faces=np.arange(8,self.N,9);self.prior_centers=np.arange(1,self.N,3);self.prior_faces=np.arange(2,self.N,3)
        self.geometry_audit=dict(boundary_mass_relative=self.boundary_mass_relative,same_boundary_mass_relative=self.mout/base.mout-1,same_heat_relative=float(self.L[-1]/base.L[-1]-1),common_center_mass_over_boundary=float(np.max(abs(self.mmid[self.prior_centers]-base.mmid))/self.mout),common_face_mass_over_boundary=float(np.max(abs(self.m[self.prior_faces]-base.m))/self.mout))
        if max(map(abs,self.geometry_audit.values()))>MASS_GATE:raise ValueError('third mesh changes original mass/heat/common coordinate boundary')


class ThirdSolver(FeasibleSolver):
    def third(self,y):
        if self.mesh.N!=6786:raise ValueError('requires exact 6786-cell third mesh')
        progress=[];failed=[];audits=[];status='unqualified';reason=None;res=None
        try:
            res=self.evaluate(y);progress.append(dict(iteration=0,max_residual=float(max(abs(res))),L2=float(np.linalg.norm(res)),evaluations=self.eval_count));print('third initial',progress[-1],flush=True)
            for i in range(1,MAX_ITER+1):
                if max(abs(res))<=RESID:status='residual converged';break
                cap=self.steps(y);original=Solver.steps(self,y);N=self.mesh.N;changes=dict(q=int(np.sum(cap[:N]<original[:N])),t=int(np.sum(cap[N:2*N]<original[N:2*N])),logV=int(np.sum(cap[2*N:]<original[2*N:])),minimum=float(min(cap)),maximum=float(max(cap)))
                entry=dict(iteration=i,step_changes=changes,checks=[]);audits.append(entry)
                try:J,check=audited_jacobian(self.evaluate,y,cap,N,SELECTED9,trail=entry['checks'])
                except (ValueError,RuntimeError,OverflowError,FloatingPointError) as exc:entry.update(rejection=str(exc),evaluations=self.eval_count);raise
                entry['evaluations']=self.eval_count;print('third audit',i,'max',max(max(q['colored_uncolored'],q['uncolored_half'],q['colored_half']) for q in check),'eval',self.eval_count,flush=True)
                if not all(q['qualified'] for q in check):raise ValueError('independent fixed-column Jacobian parity below required accuracy')
                with warnings.catch_warnings():
                    warnings.simplefilter('error',MatrixRankWarning);d=spsolve(J,-res)
                if not np.isfinite(d).all():raise ValueError('nonfinite sparse Newton step')
                norm=np.linalg.norm(res);accepted=False
                for k in range(11):
                    alpha=2.**(-k);trial=y+alpha*d
                    try:r=self.evaluate(trial)
                    except (ValueError,OverflowError,FloatingPointError) as exc:failed.append(dict(iteration=i,alpha=alpha,reason=str(exc)));continue
                    if np.linalg.norm(r)<=(1-1e-4*alpha)*norm:
                        y=trial;res=r;accepted=True;progress.append(dict(iteration=i,alpha=alpha,max_residual=float(max(abs(res))),L2=float(np.linalg.norm(res)),evaluations=self.eval_count));print('third accepted',progress[-1],flush=True);break
                    failed.append(dict(iteration=i,alpha=alpha,reason='physical residual L2 did not meet Armijo'))
                if not accepted:raise ValueError('frozen physical line search rejected every step')
            if res is not None and max(abs(res))<=RESID:status='residual converged'
            if status!='residual converged':reason='frozen accepted iteration cap'
        except (ValueError,RuntimeError,OverflowError,FloatingPointError,MatrixRankWarning) as exc:reason=str(exc)
        return dict(status=status,reason=reason,history=progress,rejected_trials=failed,derivative_audits=audits,evaluations=self.eval_count,qualified=bool(status=='residual converged' and reason is None)),y


def common_diffs(prior,third,prior_solver,third_solver,prior_y,third_y):
    p=prior_solver.states(prior_y);z=third_solver.states(third_y);i=third_solver.mesh.prior_centers;j=third_solver.mesh.prior_faces
    expected={'P':p['P'],'T':p['T'],'rho':p['rho'],'rface':np.asarray(prior['rface']),'L':np.asarray(prior['L'])};actual={'P':z['P'][i],'T':z['T'][i],'rho':z['rho'][i],'rface':np.asarray(third['rface'])[j],'L':np.asarray(third['L'])[j]}
    errors={k:(actual[k]/v-1).tolist() for k,v in expected.items()};maxima={k:max(map(abs,v)) for k,v in errors.items()};return errors,maxima


def verify(old,profile,cachefile,proof,original,diagnostic,retry,report):
    a=json.loads(authenticate(original,ORIGINAL_SHA).read_text());b=json.loads(authenticate(diagnostic,DIAGNOSTIC_SHA).read_text());p=json.loads(authenticate(retry,RETRY_SHA).read_text());r=p['retry'];co=a['runs'][1]['coarse']
    if a['qualified'] or b['qualified'] or p['qualified'] or not r['qualified'] or r['mesh_qualified'] or not r['independent']['qualified'] or not co['qualified'] or p['original_independent_seed_rejections']!=751 or not p['original_refinement_rejected'] or p['conditional_archive_mesh_qualified']:raise ValueError('prior exact positive physical/negative mesh gates changed')
    c=json.loads(authenticate(cachefile,CACHE_SHA).read_text());pr=json.loads(authenticate(proof,PROOF_SHA).read_text());cond=FastConductivity(old/'kap/preprocessor/condtabl.d');cells={z['case']['zone']:Cell(z['case'],z['arrays'],c['opacity_t_axis'],cond) for z in c['cells']}
    if set(cells)!=set(ZONES) or not pr['qualified']:raise ValueError('required exact approved source cache unavailable')
    f=authenticate(profile,PROFILE_SHA);ls=f.read_text().splitlines();header=dict(zip(ls[1].split(),ls[2].split()));rows=np.genfromtxt(f,names=True,skip_header=5);ms=float(header['msun']);mstar=ms*float(header['star_mass']);base=Mesh(rows,ms,mstar,3);third=Mesh9(base);bc=fixed_boundary(cells[24],base.Pout,base.Tout);prior=r['state'];y3=np.r_[prior['q'],prior['t'],prior['logV']]
    if base.N!=2262 or third.N!=6786:raise ValueError('wrong frozen spatial levels')
    solver3=Solver(base,cells,bc);print('audit inherited qualified 3x physical state',flush=True);audit3,state3=final_audit(solver3,y3)
    if audit3!=r['independent'] or state3['common']!=prior['common'] or not audit3['qualified']:raise ValueError('inherited qualified 3x exact source/physical audit changed')
    out=dict(scope='conditional archive-initialized third finite-interior spatial level only; no independent star',original_sha256=ORIGINAL_SHA,diagnostic_sha256=DIAGNOSTIC_SHA,retry_sha256=RETRY_SHA,original_independent_seed_rejections=751,original_refinement_rejected=True,original_coarse_qualified=True,original_3x_physical_qualified=True,original_1_to_3_mesh_qualified=False,original_1_to_3_mesh_relative=r['mesh_relative'],inherited_3x_independent_audit=audit3,geometry=third.geometry_audit,third_cells=third.N,selected_columns=SELECTED9,source_cache_sha256=CACHE_SHA,source_proof_sha256=PROOF_SHA,independent_initialization_qualified=False,qualified=False)
    progress=report.with_suffix('.progress.json');progress.write_text(json.dumps(out,indent=2,sort_keys=True,allow_nan=False)+'\n');solver9=ThirdSolver(third,cells,bc)
    try:
        seed=refined_seed(base,y3,third,bc);res,y9=solver9.third(seed);out['third']=res;progress.write_text(json.dumps(out,indent=2,sort_keys=True,allow_nan=False)+'\n')
        if res['qualified']:
            try:
                print('independent third physical audit',flush=True);audit9,state9=final_audit(solver9,y9);res.update(independent=audit9,state=state9,qualified=bool(audit9['qualified']))
                if res['qualified']:
                    errors,maxima=common_diffs(prior,state9,solver3,solver9,y3,y9);subset={k:float(np.max(abs(np.asarray(state9['common'][k])/np.asarray(prior['common'][k])-1))) for k in prior['common']};ratio={k:subset[k]/r['mesh_relative'][k] if r['mesh_relative'][k] else None for k in subset};res.update(relative_3_to_9_all2262=errors,max_3_to_9_all2262=maxima,max_3_to_9_original754_subset=subset,subset_ratio_vs_original_1_to_3=ratio,mesh_3_to_9_qualified=bool(max(maxima.values())<=MESH_GATE))
            except (ValueError,RuntimeError,OverflowError,FloatingPointError) as exc:res.update(independent_rejection=str(exc),qualified=False)
    except (ValueError,RuntimeError,OverflowError,FloatingPointError) as exc:out.update(third_rejection=str(exc))
    out['conditional_3_to_9_mesh_qualified']=bool(out.get('third',{}).get('qualified') and out.get('third',{}).get('mesh_3_to_9_qualified',False));report.write_text(json.dumps(out,indent=2,sort_keys=True,allow_nan=False)+'\n')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for n in ('old','profile','cachefile','proof','original','diagnostic','retry','report'):p.add_argument('--'+n.replace('_','-'),dest=n,type=Path,required=True)
    verify(**vars(p.parse_args()))
