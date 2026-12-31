"""Explicit fixed initial-anchor numerical predictor, unchanged native P/H root."""
import argparse
import json
import math
from pathlib import Path
import subprocess
import numpy as np
from verify_mesa_finite_core import Profile,ZONES_SHA
from verify_mesa_core_profile import PROFILE_SHA,PROBE_SHA,physical_abundance,verify_versions
from verify_mesa_builder_constraints import ARCHIVE_SHA256,MASS_SHA,authenticate
from verify_mesa_composition_energy import AUTHOR_PINS
from verify_native_mixed_pp import ZONE,NATIVE_CAP,DATA,relative,METHOD_TOL,bare_rates
from verify_native_mixed_pp_isobaric import NEWTON_TOL,PRESSURE_H_TOL
from verify_native_mixed_two_cell import (MeasuredNativeEOS,TwoCell,solve_control,compare,analytic_exchange,RTOL,ATOL,maxabs,QUAD_COUNTS)
from verify_native_two_cell_jacobian import (BASELINE_SHA,ORIGINAL_NEGATIVE_SHA,COMP_STEPS,WHOLE_STEPS,COMP_TOL,JAC_TOL,CROSS_D_TOL,RATE_DLOG_TOL,VALIDATION_CAP,LOGD_ROWS,
    native_comp_partial,implicit_sensitivity,build_jacobian,whole_rhs_fd,matrix_errors,compare_native_partials,coordinates_from,SuppliedJacobian,rate_slopes,independent_rate_fd)

SEMINEG_SHA='24b5b0936941daf0217e06ad7bb24e55624051983e6fcaf6e353829b178aa456'
ROOT_PARITY_TOL=1e-9
NONSTIFF_RHS_TOL=1e-6
RHS_FLOOR=1e-8
LOGD_EFFECTIVE_TOL=1e-9


class FixedAnchorSeed:
    """Deterministic approximate initial guess only, all states still native solved."""
    def __init__(self,zone):
        self.zone=zone;state=np.zeros(14);q=zone.thermal(state,True);before=zone.eos.calls
        self.logs=np.log(np.column_stack((zone.r0,zone.t0)));self.sensitivity=np.asarray([implicit_sensitivity(zone,q,i,native_comp_partial(zone,state,q,i,COMP_STEPS[1])) for i in range(2)])
        self.native_init_cost=zone.eos.calls-before;self.requests=0;self.max_log_displacement=0.
    def __call__(self,i,local):
        z=np.asarray(local,dtype=float)
        if z.shape!=(7,) or not np.isfinite(z).all():raise ValueError('invalid fixed-anchor predictor coordinate')
        guess=self.logs[i]+self.sensitivity[i]@z[:4]
        if not np.isfinite(guess).all():raise ValueError('invalid fixed-anchor predictor seed')
        self.requests+=1;self.max_log_displacement=max(self.max_log_displacement,maxabs(guess-self.logs[i]))
        # Actual native pressure/enthalpy solver validates this exact guess
        # against unchanged source and global log bounds, without fallback.
        return guess
    def diagnostics(self):return dict(initialization_native_calls=self.native_init_cost,requests=self.requests,maximum_log_displacement=self.max_log_displacement)


class PredictorJacobian(SuppliedJacobian):
    def __init__(self,zone,burn):
        self.seed=FixedAnchorSeed(zone);zone.pressure_seed=self.seed;super().__init__(zone,burn)
    def diagnostics(self):return {**super().diagnostics(),'fixed_anchor_seed':self.seed.diagnostics()}


def root_parity(reference,candidate,independent):
    # Each is rho,temp,native-point; no predictor approximate result exposed.
    a=np.array([reference[0],reference[1],reference[2]['energy'],reference[2]['pressure']]);b=np.array([candidate[0],candidate[1],candidate[2]['energy'],candidate[2]['pressure']]);c=np.array([independent[0],independent[1],independent[2]['energy'],independent[2]['pressure']])
    return max(relative(x,y) for aa,bb in ((a,b),(a,c),(b,c)) for x,y in zip(aa,bb))


def rhs_parity(fixed,predicted,J):
    a=np.asarray(fixed);b=np.asarray(predicted);delta=abs(a-b);rows=[k for k in range(14) if k not in LOGD_ROWS]
    effective=max(delta[i]/max(abs(J[i,i]),1.) for i in LOGD_ROWS)
    nonstiff=maxabs(delta[rows]/np.maximum(np.maximum(abs(a[rows]),abs(b[rows])),RHS_FLOOR))
    return dict(nonstiff_relative=nonstiff,logD_effective_coordinate_error=effective,raw_logD_absolute=maxabs(delta[list(LOGD_ROWS)]))


def validate(driver,rho,temp,base,previous):
    eos=MeasuredNativeEOS(driver);eos.cap=VALIDATION_CAP;cases=[]
    try:
        zone=TwoCell(rho,temp,base,eos);prior=previous['results'][3]
        if not np.array_equal(np.asarray(prior['initial_molar']),zone.y0) or not np.array_equal(np.asarray(prior['initial_enthalpy']),zone.h0) or prior['Pext']!=zone.p_ext:raise ValueError('verified initial source metadata changed')
        seed=FixedAnchorSeed(zone)
        midpoint=coordinates_from(zone,analytic_exchange(zone.y0,.5),analytic_exchange(zone.h0,.5),np.zeros((2,3)))
        end=coordinates_from(zone,prior['final_molar'],prior['final_enthalpy'],prior['extents'])
        controls=(('initial_burn_mix',np.zeros(14),True),('pure_analytic_midpoint',midpoint,False),('pure_midpoint_burn_mix_rhs',midpoint,True),('prior_BDF_endpoint_burn_mix_rhs',end,True))
        for name,state,burn in controls:
            zone.pressure_seed=None;before=eos.calls;q=zone.thermal(state,burn);fixed=zone.rhs(0.,state,burn);local=np.asarray(state).reshape(2,7);root_errors=[];root_residuals=[];fixed_iterations=[];predicted_iterations=[]
            for i,a in enumerate(q['ab']):
                direct=zone.inv.solve(a,q['h'][i]);pred=zone.inv.solve(a,q['h'][i],initial_logs=seed(i,local[i]));ind=zone.inv.independent_endpoint(a,q['h'][i])
                root_errors.append(root_parity(direct,pred,ind));root_residuals.extend([direct[4],pred[4]]);fixed_iterations.append(direct[3]);predicted_iterations.append(pred[3])
            zone.pressure_seed=seed;predicted=zone.rhs(0.,state,burn)
            coarse,cp=build_jacobian(zone,state,burn,COMP_STEPS[0]);fine,fp=build_jacobian(zone,state,burn,COMP_STEPS[1]);fd1=whole_rhs_fd(zone,state,burn,WHOLE_STEPS[0]);fd2=whole_rhs_fd(zone,state,burn,WHOLE_STEPS[1])
            rpar=rhs_parity(fixed,predicted,fine);parity=matrix_errors(fine,fd2);fdstep=matrix_errors(fd1,fd2);compstep=compare_native_partials(cp,fp)
            rates=max(max(relative(a,b) for a,b in zip(rate_slopes(t),independent_rate_fd(t))) for t in q['temp'])
            gates=dict(root_parity=max(root_errors)<=ROOT_PARITY_TOL,root_residual=max(root_residuals)<=NEWTON_TOL,direct_RHS_parity=rpar['nonstiff_relative']<=NONSTIFF_RHS_TOL and rpar['logD_effective_coordinate_error']<=LOGD_EFFECTIVE_TOL,
                       comp_partial_step=compstep<=COMP_TOL,whole_rhs_parity=max(parity[k] for k in ('row_scaled','nonstiff_column_scaled','logD_row_scaled'))<=JAC_TOL,whole_rhs_fd_convergence=max(fdstep[k] for k in ('row_scaled','nonstiff_column_scaled','logD_row_scaled'))<=JAC_TOL,
                       cross_logD=max(parity['cross_logD_exchange'],fdstep['cross_logD_exchange'])<=CROSS_D_TOL,unused_extent_cols=parity['extent_columns_exact'] and fdstep['extent_columns_exact'],rate_slope=rates<=RATE_DLOG_TOL)
            cases.append(dict(name=name,burn=burn,state=state.tolist(),rho=q['rho'].tolist(),temp=q['temp'].tolist(),native_calls=eos.calls-before,root_parity=max(root_errors),max_root_residual=max(root_residuals),fixed_iterations=fixed_iterations,predicted_iterations=predicted_iterations,direct_rhs_parity=rpar,
                              comp_fd_refinement=compstep,whole_rhs_parity=parity,whole_rhs_fd_refinement=fdstep,rate_slope_relative=rates,gates={k:bool(v) for k,v in gates.items()},qualified=all(gates.values())))
        return dict(case_count=len(cases),cases=cases,native_calls=eos.calls,exact_cache_hits=eos.exact_cache_hits,anchor_diagnostic=seed.diagnostics(),qualified=all(c['qualified'] for c in cases))
    except (ValueError,RuntimeError,OverflowError,FloatingPointError,subprocess.TimeoutExpired) as exc:return dict(case_count=len(cases),cases=cases,native_calls=eos.calls,exact_cache_hits=eos.exact_cache_hits,qualified=False,rejection=str(exc))


def verify(new,old,profile,driver,author_archive,author,mass,baseline,semineg,report):
    verify_versions(new,old);authenticate(author_archive,ARCHIVE_SHA256)
    for f,h in AUTHOR_PINS.items():authenticate(author/f,h)
    table={tuple(map(int,l.split()[:2])):float(l.split()[2]) for l in authenticate(mass,MASS_SHA).read_text().splitlines()[5:]}
    previous=json.loads(authenticate(baseline,BASELINE_SHA).read_text());earlier=json.loads(authenticate(semineg,SEMINEG_SHA).read_text());failed=previous['results'][4];semi=earlier['candidate']
    if previous['qualified'] or failed['qualified'] or failed['native_calls']!=NATIVE_CAP or failed['diagnostic']['stage']!='ode_integration':raise ValueError('original exact capped baseline changed')
    if earlier['qualified_method_control'] or not earlier['validation']['qualified'] or semi['qualified'] or semi['native_calls']!=NATIVE_CAP or semi['diagnostic']['stage']!='quadrature65':raise ValueError('semianalytic exact capped baseline changed')
    p=Profile(profile);row=next(r for r in p.rows if int(r['zone'])==ZONE);rho=10**float(row['logRho']);temp=float(row['temperature']);base=physical_abundance(row,table)
    validation=validate(driver,rho,temp,base,previous);candidate=None;comparison=None;qualified=False
    if validation['qualified']:
        candidate=solve_control(driver,rho,temp,base,True,'Radau',.125,jacobian_factory=PredictorJacobian)
        if candidate['completed']:
            comparison=compare(previous['results'][3],candidate)
            qualified=candidate['qualified'] and max(comparison.values())<=METHOD_TOL and candidate['Pext']==previous['results'][3]['Pext']
    out=dict(scope='deterministic fixed-initial-anchor numerical seed only, exact native P/H root and same semianalytic callback; no model or full M3 claim',baseline_original_negative_sha256=ORIGINAL_NEGATIVE_SHA,baseline_instrumented_sha256=BASELINE_SHA,baseline_semianalytic_negative_sha256=SEMINEG_SHA,
        baseline_failed_native_calls=failed['native_calls'],baseline_semianalytic_failed_native_calls=semi['native_calls'],baseline_semianalytic_failed_stage=semi['diagnostic']['stage'],baseline_original_qualified=False,baseline_semianalytic_qualified=False,
        profile_sha256=PROFILE_SHA,zones_sha256=ZONES_SHA,source_driver_sha256=PROBE_SHA,source_archive_sha256=ARCHIVE_SHA256,rate_source_sha256=DATA['rate_sha256'],mass_source_sha256=MASS_SHA,
        frozen=dict(root_parity=ROOT_PARITY_TOL,root_residual=NEWTON_TOL,nonstiff_rhs_parity=NONSTIFF_RHS_TOL,rhs_floor=RHS_FLOOR,logD_effective_coordinate=LOGD_EFFECTIVE_TOL,comp_steps=COMP_STEPS,whole_rhs_steps=WHOLE_STEPS,comp_tolerance=COMP_TOL,jac_tolerance=JAC_TOL,cross_logD=CROSS_D_TOL,rate_slope=RATE_DLOG_TOL,validation_cap=VALIDATION_CAP,candidate_cap=NATIVE_CAP,rtol=RTOL,atol=ATOL,quadrature_counts=QUAD_COUNTS,max_step=.125,method_comparison=METHOD_TOL),
        validation=validation,candidate=candidate,comparison_to_qualified_BDF=comparison,qualified_method_control=bool(qualified),original_BDF_refinement_independently_validated=False)
    report.write_text(json.dumps(out,indent=2,sort_keys=True,allow_nan=False)+'\n')


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    for n in ('new','old','profile','driver','author_archive','author','mass','baseline','semineg','report'):a.add_argument('--'+n.replace('_','-'),dest=n,type=Path,required=True)
    verify(**vars(a.parse_args()))
