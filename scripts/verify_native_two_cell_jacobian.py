"""Semianalytic independent-method efficiency study, same bounded native model."""
import argparse
import json
import math
from pathlib import Path
import subprocess
import numpy as np
from stel_evo.hydrogen import A,Z,SPECIES
from verify_mesa_finite_core import Profile,ZONES_SHA
from verify_mesa_core_profile import PROFILE_SHA,PROBE_SHA,physical_abundance,verify_versions
from verify_mesa_builder_constraints import ARCHIVE_SHA256,MASS_SHA,authenticate
from verify_mesa_composition_energy import AUTHOR_PINS
from verify_native_mixed_pp import ZONE,DURATION,NATIVE_CAP,P,D,H3,H4,RR,Q,NU,DATA,bare_rates,relative
from verify_native_mixed_pp_isobaric import pressure_enthalpy_jacobian
from verify_native_mixed_two_cell import (MeasuredNativeEOS,TwoCell,analytic_exchange,solve_control,compare,RTOL,ATOL,MIX_FACTOR,Y_SCALE,H_SCALE,METHOD_TOL,maxabs)

BASELINE_SHA='3733802a47aac3773f7b49e1c006d4cfa5ae36cfff4da1c431e8438c3424a0a8'
ORIGINAL_NEGATIVE_SHA='6a6a8815690212be6e81a910f05c4550a7b98d29ff112866b3ae92152d2cc703'
COMP_STEPS=(1e-3,5e-4)
WHOLE_STEPS=(1e-3,5e-4)
COMP_TOL=1e-3
COMP_FLOOR=1e-12
JAC_TOL=1e-4
JAC_FLOOR=1e-8
CROSS_D_TOL=1e-3
RATE_DLOG_STEP=1e-5
RATE_DLOG_TOL=1e-7
LOGD_ROWS=(0,7)
EXTENT_COLS=(4,5,6,11,12,13)
VALIDATION_CAP=5000


def rate_slopes(temp):
    """Analytic dln(k)/dln(T) of the same three scalar REACLIB sets."""
    t=temp*1e-9;features=(1.,1/t,t**(-1/3),t**(1/3),t,t**(5/3),math.log(t));der=(0.,-1/t,-t**(-1/3)/3,t**(1/3)/3,t,5*t**(5/3)/3,1.)
    out=[]
    for i in RR:
        weights=[];slopes=[]
        for s in DATA['reactions'][i]['sets']:
            weights.append(math.exp(math.fsum(a*b for a,b in zip(s['a'],features))))
            slopes.append(math.fsum(a*b for a,b in zip(s['a'],der)))
        out.append(math.fsum(w*d for w,d in zip(weights,slopes))/math.fsum(weights))
    if not np.isfinite(out).all():raise ValueError('invalid analytic bare-rate slope')
    return np.asarray(out)


def independent_rate_fd(temp):
    h=RATE_DLOG_STEP
    return np.log(bare_rates(temp*math.exp(h))/bare_rates(temp*math.exp(-h)))/(2*h)


def molar_coordinate_jacobian(y):
    """Exact local (logD, scaled He3, scaled He4, H) abundance derivatives."""
    d=np.zeros((len(A),4));d[D,0]=y[D];d[P,0]=-2*y[D];d[H3,1]=Y_SCALE;d[P,1]=-3*Y_SCALE;d[H4,2]=Y_SCALE;d[P,2]=-4*Y_SCALE
    if maxabs(A@d)>1e-15:raise ValueError('molar derivative baryon invariant')
    return d


def native_comp_partial(zone,state,q,i,step):
    """Only source-native composition terms at fixed baryonic rho/T are FD."""
    c=np.zeros((2,4));rho=q['rho'][i];temp=q['temp'][i]
    for k in range(3):
        plus=np.asarray(state,dtype=float).copy();minus=plus.copy();plus[7*i+k]+=step;minus[7*i+k]-=step
        ap=zone.decode(plus)[0][i];am=zone.decode(minus)[0][i]
        pp=zone.eos.point(rho,temp,ap);pm=zone.eos.point(rho,temp,am)
        c[0,k]=math.log(pp['pressure']/pm['pressure'])/(2*step)
        c[1,k]=(pp['energy']-pm['energy'])/(2*step*zone.inv.h0)
    # Physical enthalpy coordinate changes target H, not EOS composition.
    c[1,3]=-H_SCALE/zone.inv.h0
    if not np.isfinite(c).all():raise ValueError('nonfinite native composition partial')
    return c


def implicit_sensitivity(zone,q,i,partial):
    J=pressure_enthalpy_jacobian(q['points'][i],q['rho'][i],q['temp'][i],zone.p_ext,zone.inv.h0)
    try:result=-np.linalg.solve(J,partial)
    except np.linalg.LinAlgError as exc:raise ValueError('singular native source derivative') from exc
    if not np.isfinite(result).all():raise ValueError('invalid implicit source sensitivity')
    return result


def flux_jacobian(y,flux,dydz,thermo,slopes):
    dr,dt=thermo;p=y[P];d=y[D];h3=y[H3]
    if min(p,d,h3)<=0:raise ValueError('invalid positive source derivative state')
    return np.asarray([flux[0]*(dr+slopes[0]*dt+2*dydz[P]/p),
                       flux[1]*(dr+slopes[1]*dt+dydz[P]/p+dydz[D]/d),
                       flux[2]*(dr+slopes[2]*dt+2*dydz[H3]/h3)])


def build_jacobian(zone,state,burn,comp_step):
    q=zone.thermal(state,burn);state=np.asarray(state).reshape(2,7);dy=[molar_coordinate_jacobian(y) for y in q['y']];partials=[];df=[];diff=[]
    for i in range(2):
        if not burn:
            partials.append(np.zeros((2,4)));df.append(np.zeros((3,4)));diff.append(0.);continue
        c=native_comp_partial(zone,state.ravel(),q,i,comp_step);partials.append(c);s=implicit_sensitivity(zone,q,i,c);slopes=rate_slopes(q['temp'][i]);f=q['flux'][i];y=q['y'][i];df.append(flux_jacobian(y,f,dy[i],s,slopes))
        k=bare_rates(q['temp'][i]);eq=.5*k[0]/k[1]*y[P];diff.append(-f[0]*math.expm1(state[i,0]-math.log(eq/zone.y0[i,D])))
    J=np.zeros((14,14));zero_y=np.zeros_like(dy[0]);zero_f=np.zeros((3,4));hcoord=np.array([0.,0.,0.,H_SCALE])
    for i in range(2):
        YD=q['y'][i,D];F0=(DURATION*diff[i]+q['mix'][i,D])/YD
        for j in range(2):
            local=j==i;own=dy[j] if local else zero_y;other=zero_y if local else dy[j];nuc=df[i] if local else zero_f
            dm=MIX_FACTOR*(other-own);dmh=-MIX_FACTOR*hcoord if local else MIX_FACTOR*hcoord
            dlog=(DURATION*(nuc[0]-nuc[1])+dm[D])/YD-F0*own[D]/YD
            block=np.vstack((dlog,(DURATION*(nuc[1]-2*nuc[2])+dm[H3])/Y_SCALE,(DURATION*nuc[2]+dm[H4])/Y_SCALE,
                             (DURATION*((Q-NU)@nuc)+dmh)/H_SCALE,DURATION*nuc/zone.ext_scale))
            J[7*i:7*i+7,7*j:7*j+4]=block
    if not np.isfinite(J).all() or np.any(J[:,EXTENT_COLS]!=0):raise ValueError('invalid semianalytic RHS Jacobian')
    return J,np.asarray(partials)


class SuppliedJacobian:
    def __init__(self,zone,burn):self.zone=zone;self.burn=burn;self.calls=0;self.native_calls=0
    def __call__(self,t,state):
        self.calls+=1;before=self.zone.eos.calls
        try:return build_jacobian(self.zone,state,self.burn,COMP_STEPS[1])[0]
        finally:self.native_calls+=self.zone.eos.calls-before
    def diagnostics(self):return dict(calls=self.calls,new_native_calls=self.native_calls,composition_fd_step=COMP_STEPS[1])


def whole_rhs_fd(zone,state,burn,h):
    out=[]
    for k in range(14):
        plus=np.asarray(state,dtype=float).copy();minus=plus.copy();plus[k]+=h;minus[k]-=h
        out.append((zone.rhs(0.,plus,burn)-zone.rhs(0.,minus,burn))/(2*h))
    return np.asarray(out).T


def matrix_errors(a,b):
    a=np.asarray(a);b=np.asarray(b);d=abs(a-b);scale=np.maximum(np.maximum(abs(a),abs(b)),JAC_FLOOR)
    # Normalized per-row errors, and per-column after excluding huge log-D
    # stiffness rows; neither can mask other kinetic/energy/mixing blocks.
    rows=maxabs(np.max(d,axis=1)/np.max(scale,axis=1));m=np.array([k for k in range(14) if k not in LOGD_ROWS]);cols=maxabs(np.max(d[m,:],axis=0)/np.max(scale[m,:],axis=0))
    stiff=maxabs(np.max(d[list(LOGD_ROWS),:],axis=1)/np.max(scale[list(LOGD_ROWS),:],axis=1));cross=max(relative(a[0,7],b[0,7]),relative(a[7,0],b[7,0]))
    return dict(row_scaled=rows,nonstiff_column_scaled=cols,logD_row_scaled=stiff,cross_logD_exchange=cross,extent_columns_exact=(not np.any(a[:,EXTENT_COLS]) and not np.any(b[:,EXTENT_COLS])))


def compare_native_partials(a,b):return maxabs((a-b)/np.maximum(np.maximum(abs(a),abs(b)),COMP_FLOOR))


def coordinates_from(zone,y,h,ext):
    y=np.asarray(y);h=np.asarray(h);ext=np.asarray(ext);state=[]
    for i in range(2):
        if y[i,D]<=0:raise ValueError('verification source state D nonpositive')
        state.append([math.log(y[i,D]/zone.y0[i,D]),(y[i,H3]-zone.y0[i,H3])/Y_SCALE,(y[i,H4]-zone.y0[i,H4])/Y_SCALE,(h[i]-zone.h0[i])/H_SCALE,*(ext[i]/zone.ext_scale)])
    state=np.asarray(state).ravel();ab,hcheck,xicheck=zone.decode(state)
    if maxabs(np.asarray([a.Y for a in ab])-y)>1e-14 or maxabs(hcheck-h)>2. or maxabs(xicheck-ext)>1e-14:raise ValueError('verification coordinate reconstruction changed source state')
    return state


def validate(driver,rho,temp,base,previous):
    eos=MeasuredNativeEOS(driver);eos.cap=VALIDATION_CAP;cases=[]
    try:
        zone=TwoCell(rho,temp,base,eos);prior=previous['results'][3]
        if not np.array_equal(np.asarray(prior['initial_molar']),zone.y0) or not np.array_equal(np.asarray(prior['initial_enthalpy']),zone.h0) or prior['Pext']!=zone.p_ext:raise ValueError('verified initial source metadata changed')
        midpoint=coordinates_from(zone,analytic_exchange(zone.y0,.5),analytic_exchange(zone.h0,.5),np.zeros((2,3)))
        end=coordinates_from(zone,prior['final_molar'],prior['final_enthalpy'],prior['extents'])
        controls=(('initial_burn_mix',np.zeros(14),True),('pure_analytic_midpoint',midpoint,False),('pure_midpoint_burn_mix_rhs',midpoint,True),('prior_BDF_endpoint_burn_mix_rhs',end,True))
        for name,state,burn in controls:
            before=eos.calls;q=zone.thermal(state,burn);coarse,cp=build_jacobian(zone,state,burn,COMP_STEPS[0]);fine,fp=build_jacobian(zone,state,burn,COMP_STEPS[1]);fd1=whole_rhs_fd(zone,state,burn,WHOLE_STEPS[0]);fd2=whole_rhs_fd(zone,state,burn,WHOLE_STEPS[1])
            parity=matrix_errors(fine,fd2);fdstep=matrix_errors(fd1,fd2);compstep=compare_native_partials(cp,fp)
            rates=max(max(relative(a,b) for a,b in zip(rate_slopes(t),independent_rate_fd(t))) for t in q['temp'])
            gates=dict(comp_partial_step=compstep<=COMP_TOL,whole_rhs_parity=max(parity[k] for k in ('row_scaled','nonstiff_column_scaled','logD_row_scaled'))<=JAC_TOL,
                       whole_rhs_fd_convergence=max(fdstep[k] for k in ('row_scaled','nonstiff_column_scaled','logD_row_scaled'))<=JAC_TOL,
                       cross_logD=max(parity['cross_logD_exchange'],fdstep['cross_logD_exchange'])<=CROSS_D_TOL,
                       unused_extent_cols=parity['extent_columns_exact'] and fdstep['extent_columns_exact'],rate_slope=rates<=RATE_DLOG_TOL)
            cases.append(dict(name=name,burn=burn,state=state.tolist(),rho=q['rho'].tolist(),temp=q['temp'].tolist(),native_calls=eos.calls-before,comp_fd_refinement=compstep,whole_rhs_parity=parity,whole_rhs_fd_refinement=fdstep,rate_slope_relative=rates,gates={k:bool(v) for k,v in gates.items()},qualified=all(gates.values())))
        return dict(case_count=len(cases),cases=cases,native_calls=eos.calls,exact_cache_hits=eos.exact_cache_hits,qualified=all(c['qualified'] for c in cases))
    except (ValueError,RuntimeError,OverflowError,FloatingPointError,subprocess.TimeoutExpired) as exc:return dict(case_count=len(cases),cases=cases,native_calls=eos.calls,exact_cache_hits=eos.exact_cache_hits,qualified=False,rejection=str(exc))


def verify(new,old,profile,driver,author_archive,author,mass,baseline,report):
    verify_versions(new,old);authenticate(author_archive,ARCHIVE_SHA256)
    for f,h in AUTHOR_PINS.items():authenticate(author/f,h)
    table={tuple(map(int,l.split()[:2])):float(l.split()[2]) for l in authenticate(mass,MASS_SHA).read_text().splitlines()[5:]}
    previous=json.loads(authenticate(baseline,BASELINE_SHA).read_text());failed=previous['results'][4]
    if previous['qualified'] or failed['qualified'] or failed['native_calls']!=NATIVE_CAP or failed['diagnostic']['stage']!='ode_integration':raise ValueError('original exact capped baseline changed')
    p=Profile(profile);row=next(r for r in p.rows if int(r['zone'])==ZONE);rho=10**float(row['logRho']);temp=float(row['temperature']);base=physical_abundance(row,table)
    valid=validate(driver,rho,temp,base,previous);candidate=None;comparison=None;qualified=False
    # Separate validation source cache/calls never participate in candidate.
    if valid['qualified']:
        candidate=solve_control(driver,rho,temp,base,True,'Radau',.125,jacobian_factory=SuppliedJacobian)
        if candidate['completed']:
            comparison=compare(previous['results'][3],candidate)
            qualified=candidate['qualified'] and max(comparison.values())<=METHOD_TOL and candidate['Pext']==previous['results'][3]['Pext']
    output=dict(scope='semianalytic native two-cell Radau method efficiency only; same reduced manufactured model; not fully analytic native EOS derivative or M3 completion',baseline_instrumented_sha256=BASELINE_SHA,baseline_original_negative_sha256=ORIGINAL_NEGATIVE_SHA,baseline_failed_stage=failed['diagnostic']['stage'],baseline_failed_native_calls=failed['native_calls'],baseline_original_qualified=False,
        profile_sha256=PROFILE_SHA,zones_sha256=ZONES_SHA,source_driver_sha256=PROBE_SHA,source_archive_sha256=ARCHIVE_SHA256,mass_source_sha256=MASS_SHA,rate_source_sha256=DATA['rate_sha256'],
        frozen=dict(comp_steps=COMP_STEPS,whole_rhs_steps=WHOLE_STEPS,comp_tolerance=COMP_TOL,comp_floor=COMP_FLOOR,jac_tolerance=JAC_TOL,jac_floor=JAC_FLOOR,cross_logD=CROSS_D_TOL,rate_dlog_step=RATE_DLOG_STEP,rate_dlog_tolerance=RATE_DLOG_TOL,validation_cap=VALIDATION_CAP,candidate_native_cap=NATIVE_CAP,rtol=RTOL,atol=ATOL,candidate_max_step=.125,method_comparison=METHOD_TOL),
        validation=valid,candidate=candidate,comparison_to_qualified_BDF=comparison,qualified_method_control=bool(qualified),original_BDF_refinement_independently_validated=False)
    report.write_text(json.dumps(output,indent=2,sort_keys=True,allow_nan=False)+'\n')


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    for n in ('new','old','profile','driver','author_archive','author','mass','baseline','report'):a.add_argument('--'+n.replace('_','-'),dest=n,type=Path,required=True)
    verify(**vars(a.parse_args()))
