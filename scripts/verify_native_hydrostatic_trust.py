"""Independent trust-region root method, preserving frozen HYBR rejection."""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares
from verify_mesa_finite_core import Profile,ZONES_SHA
from verify_mesa_core_profile import PROFILE_SHA,PROBE_SHA,physical_abundance,verify_versions
from verify_mesa_builder_constraints import ARCHIVE_SHA256,MASS_SHA,authenticate
from verify_mesa_composition_energy import AUTHOR_PINS
from verify_native_mixed_pp import ZONE,NATIVE_CAP,DATA,DURATION,equilibrium_seed
from verify_native_hydrostatic_shells import TOTAL_MASS
from verify_native_hydrostatic_heating import CASES,ROOT_TOL,ROOT_CAP,TIME_TOL,SPACE_TOL,ENERGY_TOL,LEDGER_TOL,WORK_TOL,STATIC_PROOF_SHA,run,compare

NEGATIVE_SHA='a549a031950ad401ea90b9a27a2318eb257454cf3c87c6df7a327e37de627d63'
FD_STEP=1e-5
COMMON_METHOD_TOL=1e-7


def trust_region(residual,guess):
    """Same residual/initial guess, independent TRF solver and exact call cap.

    Count all residual calls including central Jacobian finite differences.
    Return the formal optimizer's success and actual raw residual, never
    promote a rejected step based on residual alone.
    """
    calls=0
    def counted(x):
        nonlocal calls
        if calls>=ROOT_CAP:raise ValueError('frozen nonlinear residual call cap exceeded in trust route')
        calls+=1
        return residual(x)
    def jac(x):
        columns=[]
        for j in range(len(x)):
            a=x.copy();b=x.copy();a[j]+=FD_STEP;b[j]-=FD_STEP
            columns.append((counted(a)-counted(b))/(2*FD_STEP))
        return np.column_stack(columns)
    sol=least_squares(counted,np.asarray(guess,dtype=float),jac=jac,method='trf',loss='linear',x_scale=1.,xtol=ROOT_TOL,ftol=ROOT_TOL,gtol=ROOT_TOL,max_nfev=ROOT_CAP)
    # Existing failed-state diagnostics expect packed upper triangular factor.
    # This is only the actual returned derivative estimate; source states,
    # root success and residual are not changed.
    r=np.linalg.qr(sol.jac,mode='r');sol.r=r[np.triu_indices(len(guess))];sol.nfev=calls
    return sol


def partial_comparisons(results):
    """Observe comparisons whenever their two independently accepted endpoints exist."""
    pairs=dict(be_coarse=(0,1),be_fine=(1,2),em_fine=(5,6),method_fine=(2,6),space_coarse=(1,3),space_fine=(3,4))
    return {k:compare(results[i],results[j]) for k,(i,j) in pairs.items() if results[i]['qualified'] and results[j]['qualified']}


def add_partial_report(out):
    """Append observational fields without altering original report/gates."""
    available=partial_comparisons(out['results']);out['available_comparisons']=available
    required_time=('be_coarse','be_fine','em_fine','method_fine');out['time_criteria_evaluated']=all(k in available for k in required_time)
    out['space_criteria_evaluated']=all(k in available for k in ('space_coarse','space_fine'))
    return out


def verify(new,old,profile,driver,author_archive,author,mass,static_proof,negative,report):
    verify_versions(new,old);authenticate(author_archive,ARCHIVE_SHA256)
    for f,h in AUTHOR_PINS.items():authenticate(author/f,h)
    table={tuple(map(int,l.split()[:2])):float(l.split()[2]) for l in authenticate(mass,MASS_SHA).read_text().splitlines()[5:]}
    static=json.loads(authenticate(static_proof,STATIC_PROOF_SHA).read_text());prior=json.loads(authenticate(negative,NEGATIVE_SHA).read_text())
    if not static['qualified'] or prior['qualified'] or prior['static_proof_sha256']!=STATIC_PROOF_SHA:raise ValueError('wrong frozen original proofs')
    if tuple((r['method'],r['n'],r['steps']) for r in prior['results'])!=CASES or [j for j,r in enumerate(prior['results']) if not r['qualified']]!=[2,6]:raise ValueError('original rejection fixture changed')
    p=Profile(profile);row=next(r for r in p.rows if int(r['zone'])==ZONE);rho=10**float(row['logRho']);temp=float(row['temperature']);ab=equilibrium_seed(physical_abundance(row,table),temp)
    results=[run(driver,rho,temp,ab,*c,nonlinear_solver=trust_region) for c in CASES]
    parity={str(j):compare(a,b) for j,(a,b) in enumerate(zip(results,prior['results'])) if a['qualified'] and b['qualified']};common=bool(len(parity)==5 and max(v for d in parity.values() for v in d.values())<=COMMON_METHOD_TOL)
    comparisons={};time=False;space=False
    if all(r['qualified'] for r in results):
        comparisons=dict(be_coarse=compare(results[0],results[1]),be_fine=compare(results[1],results[2]),em_fine=compare(results[5],results[6]),method_fine=compare(results[2],results[6]),space_coarse=compare(results[1],results[3]),space_fine=compare(results[3],results[4]))
        keys=('heat','internal_energy_change','gravity_energy_change','external_work','radius_change','mean_temperature_change')
        time=max(max(comparisons[k].values()) for k in ('be_fine','em_fine','method_fine'))<=TIME_TOL and all(comparisons['be_fine'][k]<comparisons['be_coarse'][k] for k in keys)
        space=all(comparisons['space_fine'][k]<comparisons['space_coarse'][k] for k in keys) and max(comparisons['space_fine'][k] for k in keys)<=SPACE_TOL
    out=dict(scope='independent trust-region nonlinear control of exact frozen reduced hydrostatic pp-I manufactured equations; no full stellar or matched track claim',static_proof_sha256=STATIC_PROOF_SHA,original_negative_sha256=NEGATIVE_SHA,profile_sha256=PROFILE_SHA,zones_sha256=ZONES_SHA,source_driver_sha256=PROBE_SHA,source_archive_sha256=ARCHIVE_SHA256,mass_source_sha256=MASS_SHA,rate_source_sha256=DATA['rate_sha256'],frozen=dict(cases=CASES,duration=DURATION,mass=TOTAL_MASS,native_cap=NATIVE_CAP,root_tolerance=ROOT_TOL,root_call_cap_includes_jac=ROOT_CAP,fd_absolute_step=FD_STEP,same_discretization_parity_tol=COMMON_METHOD_TOL,time_tol=TIME_TOL,space_tol=SPACE_TOL,energy_tol=ENERGY_TOL,ledger_tol=LEDGER_TOL,work_tol=WORK_TOL),results=results,common_completed_parity=parity,common_parity_pass=common,all_individual_qualified=all(r['qualified'] for r in results),comparisons=comparisons,time_gate=bool(time),space_gate=bool(space),qualified=bool(common and time and space))
    # Reporting-only evidence from already independently accepted endpoints;
    # not a route recovery or change to the original all-case qualification.
    add_partial_report(out)
    report.write_text(json.dumps(out,indent=2,sort_keys=True,allow_nan=False)+'\n')


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    for n in ('new','old','profile','driver','author_archive','author','mass','static_proof','negative','report'):a.add_argument('--'+n.replace('_','-'),dest=n,type=Path,required=True)
    verify(**vars(a.parse_args()))
