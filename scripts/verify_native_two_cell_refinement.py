"""Genuine binding-step BDF refinement of the same manufactured native two cells."""
import argparse
import json
from pathlib import Path
from verify_mesa_finite_core import Profile,ZONES_SHA
from verify_mesa_core_profile import PROFILE_SHA,PROBE_SHA,physical_abundance,verify_versions
from verify_mesa_builder_constraints import ARCHIVE_SHA256,MASS_SHA,authenticate
from verify_mesa_composition_energy import AUTHOR_PINS
from verify_native_mixed_pp import ZONE,NATIVE_CAP,DATA,METHOD_TOL,relative
from verify_native_mixed_two_cell import solve_control,compare,RTOL,ATOL,QUAD_COUNTS
from verify_native_two_cell_predictor import PredictorJacobian

PREDICTOR_PROOF_SHA='6aab54a5f0dcf8f28802c6292e232e407d8a7bee977fe5b72b2dcff8d2c7df4b'
OLD_BDF_MAX_ACTUAL=.02184545169532559
OLD_BDF_HISTORY='acb30227a06c52a1926989d4b0219f561487e66180453ca0b72fd59fc863da16'
STEPS=(.01,.005)
BINDING_TOL=1e-10


def binding_step(result,prescribed):
    if not result['completed']:return dict(completed=False,qualified_binding=False)
    actual=result['diagnostic']['maximum_accepted_tau_step'];error=relative(actual,prescribed)
    if actual<=0:raise ValueError('invalid accepted time step')
    return dict(completed=True,actual=actual,prescribed=prescribed,relative=error,qualified_binding=bool(error<=BINDING_TOL and actual<=prescribed*(1+1e-12)),history=result['diagnostic']['accepted_step_history_sha256'])


def distinct_refinement(coarse,fine,b1,b2):
    return bool(b1['qualified_binding'] and b2['qualified_binding'] and b1['history']!=b2['history'] and b2['actual']<b1['actual']<OLD_BDF_MAX_ACTUAL and fine['accepted_steps']>coarse['accepted_steps'])


def verify(new,old,profile,driver,author_archive,author,mass,predictor_proof,report):
    verify_versions(new,old);authenticate(author_archive,ARCHIVE_SHA256)
    for f,h in AUTHOR_PINS.items():authenticate(author/f,h)
    table={tuple(map(int,l.split()[:2])):float(l.split()[2]) for l in authenticate(mass,MASS_SHA).read_text().splitlines()[5:]}
    prior=json.loads(authenticate(predictor_proof,PREDICTOR_PROOF_SHA).read_text());radau=prior['candidate']
    if not prior['qualified_method_control'] or not prior['validation']['qualified'] or not radau['qualified'] or prior['original_BDF_refinement_independently_validated']:raise ValueError('exact prior predictor/old-refinement proof changed')
    p=Profile(profile);row=next(r for r in p.rows if int(r['zone'])==ZONE);rho=10**float(row['logRho']);temp=float(row['temperature']);base=physical_abundance(row,table)
    if not STEPS[1]<STEPS[0]<OLD_BDF_MAX_ACTUAL:raise ValueError('invalid frozen binding step choice')
    # Recompute the same fixed initial anchor and validated callback separately
    # for each solve. No native cache, root, or trajectory from Radau used.
    results=[solve_control(driver,rho,temp,base,True,'BDF',step,jacobian_factory=PredictorJacobian) for step in STEPS]
    binding=[binding_step(r,s) for r,s in zip(results,STEPS)];distinct=distinct_refinement(results[0],results[1],binding[0],binding[1]);comparisons={}
    if all(r['completed'] for r in results):
        comparisons={'BDF_binding_refinement':compare(results[0],results[1]),'BDF_coarse_vs_prior_Radau':compare(results[0],radau),'BDF_fine_vs_prior_Radau':compare(results[1],radau)}
    same_pressure=all(r['completed'] and r['Pext']==radau['Pext'] for r in results)
    method_pass=bool(comparisons and max(v for d in comparisons.values() for v in d.values())<=METHOD_TOL)
    qualified=all(r['qualified'] for r in results) and distinct and same_pressure and method_pass
    output=dict(scope='genuinely binding BDF time step comparison in same manufactured two-cell native pp-I/exchange model; no full stellar or MESA validation',predictor_proof_sha256=PREDICTOR_PROOF_SHA,profile_sha256=PROFILE_SHA,zones_sha256=ZONES_SHA,source_driver_sha256=PROBE_SHA,source_archive_sha256=ARCHIVE_SHA256,rate_source_sha256=DATA['rate_sha256'],mass_source_sha256=MASS_SHA,
                frozen=dict(old_BDF_actual_max=OLD_BDF_MAX_ACTUAL,old_BDF_history=OLD_BDF_HISTORY,steps=STEPS,binding_relative_tolerance=BINDING_TOL,method_comparison_threshold=METHOD_TOL,rtol=RTOL,atol=ATOL,native_cap=NATIVE_CAP,quadrature_counts=QUAD_COUNTS),
                results=results,binding=binding,distinct_binding_histories=distinct,common_pressure_exact=same_pressure,comparisons=comparisons,method_comparison_pass=method_pass,qualified_binding_time_refinement=bool(qualified))
    report.write_text(json.dumps(output,indent=2,sort_keys=True,allow_nan=False)+'\n')


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    for n in ('new','old','profile','driver','author_archive','author','mass','predictor_proof','report'):a.add_argument('--'+n.replace('_','-'),dest=n,type=Path,required=True)
    verify(**vars(a.parse_args()))
