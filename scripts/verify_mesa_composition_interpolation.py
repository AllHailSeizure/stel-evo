"""Isolate original composition interpolation from the sparse Q/T derivative."""
import argparse
import json
import math
from pathlib import Path
import numpy as np
from stel_evo.mesa_core_reference import MesaCoreComposition,CONVENTION,required_stencil
from verify_mesa_finite_core import Profile,source_grid,GRID_SHA,ZONES_SHA
from verify_mesa_core_profile import PROFILE_SHA,verify_versions
from verify_mesa_builder_constraints import ARCHIVE_SHA256,authenticate,builder_mix
from verify_mesa_composition_energy import (AUTHOR_PINS,admitted,STEPS,ADMISSION,analytic_energy,native_states,interval,rel,TABLE_NATIVE_TOL)

LOCAL_QT_TOL=1e-5
POLYNOMIAL_FD_TOL=1e-6
KNOT_CONTINUITY_TOL=1e-12
KNOT_FD_TOL=1e-5
KNOT_NEAR_TOL=1e-4
DX=2.5e-5
KNOT_DX=1e-6
KNOT_ZONES=(764,673,582)
KNOTS=(.5,.6,.7)


def original_x_polynomial(X,j=None):
    """Literal mathematical form of original equal-spaced interior MESA X fit."""
    xs=np.arange(10,dtype=float)/10
    if j is None:j=int(np.searchsorted(xs,X,side='left'))
    ids=tuple(range(j-2,j+2))
    if min(ids)<0 or max(ids)>=len(xs):raise ValueError('unsupported source X cell')
    dX=xs[j]-xs[j-1];b=(X-xs[j-1])/dX
    if not 0-1e-14<=b<=1+1e-14:raise ValueError('outside original X interpolation cell')
    # Source roundoff at a knot only; no out-of-domain composition admitted.
    b=min(1.,max(0.,b))
    c=np.array([-b*(b-1)**2/2,(2-b*b*(5-3*b))/2,b*(1+b*(4-3*b))/2,b*b*(b-1)/2])
    d=np.array([-(3*b*b-4*b+1)/2,(9*b*b-10*b)/2,-(9*b*b-8*b-1)/2,b*(3*b-2)/2])/dX
    if abs(math.fsum(c)-1)>1e-14 or abs(math.fsum(d))>1e-12:raise ValueError('source polynomial invariant')
    return ids,c,d


def z_nodes(Z):
    lo=0 if Z<.02 else 1;a=lo/50;b=(lo+1)/50;w=(Z-a)/(b-a)
    if not 0<=w<=1:raise ValueError('source Z bracket')
    return ((a,1-w),(b,w))


def eps(X,Z,f,w):return np.r_[X,1-X-Z,Z*f]/w


def confirm_support(ref,rho,temp,X,Z):
    c=MesaCoreComposition(X,Z,CONVENTION);_,_,qi,ti,ws=required_stencil(rho,temp,c)
    if any((z,x,a,b) not in ref._nodes for z,x,_ in ws for a in qi for b in ti):raise ValueError('missing existing source grid node')
    return c


def native_poly(requests,i,rho,temp,X,Z,f,w,j=None):
    ids,_,_=original_x_polynomial(X,j)
    for z,_ in z_nodes(Z):
        for x in ids:requests[i,x/10,z]=(rho,temp,eps(x/10,z,f,w))


def request_direct(requests,i,rho,temp,X,Z,f,w):
    requests[i,X,Z]=(rho,temp,eps(X,Z,f,w))
    for z,_ in z_nodes(Z):requests[i,X,z]=(rho,temp,eps(X,z,f,w))


def calculate_polynomial(states,i,X,Z,j=None):
    ids,c,d=original_x_polynomial(X,j);loge=[];dloge=[]
    for z,w in z_nodes(Z):
        a=np.array([math.log(states[i,x/10,z]['energy']) for x in ids])
        loge.append(w*math.fsum(a*c));dloge.append(w*math.fsum((a-a[0])*d))
    e=math.exp(math.fsum(loge));return e,e*math.fsum(dloge)


def z_interpolated(states,i,X,Z):
    return math.exp(math.fsum(w*math.log(states[i,X,z]['energy']) for z,w in z_nodes(Z)))


def direct_derivatives(states,i,X,Z,h):
    d=(states[i,X+h,Z]['energy']-states[i,X-h,Z]['energy'])/(2*h)
    z=(z_interpolated(states,i,X+h,Z)-z_interpolated(states,i,X-h,Z))/(2*h)
    return d,z


def decomposition(local,poly,zonly,direct):
    """Additive derivative discrepancy at one fixed source state."""
    if not np.isfinite([local,poly,zonly,direct]).all() or direct==0:raise ValueError('invalid derivative comparison')
    a=(local-poly)/abs(direct);b=(poly-zonly)/abs(direct);c=(zonly-direct)/abs(direct);total=(local-direct)/abs(direct)
    return dict(local_qt=a,x_interpolation=b,z_interpolation=c,total=total,closure=abs(math.fsum((a,b,c))-total))


def verify(new,old,profile,driver,grid,author_archive,author,report):
    verify_versions(new,old);authenticate(author_archive,ARCHIVE_SHA256)
    for name,d in AUTHOR_PINS.items():authenticate(author/name,d)
    p=Profile(profile);ref,repeat=source_grid(new,driver,p,grid);selected,_=admitted(p,ref);common=selected[STEPS[0]];f,w=builder_mix(new)
    requests={};coords={};knots={};rejected=[]
    # Freeze actual common158 source states. No re-selection by energy outcome.
    for i in common:
        row,c=p.rows[i],p.comp[i];rho=10**float(row['logRho']);temp=float(row['temperature']);X=c.X;Z=c.Z;coords[i]=(rho,temp,X,Z)
        for x in (X-DX,X,X+DX):
            confirm_support(ref,rho,temp,x,Z);request_direct(requests,i,rho,temp,x,Z,f,w);native_poly(requests,i,rho,temp,x,Z,f,w)
    # Three fixed independent thermodynamic locations; eight allowed knot-side
    # values and the original strict X>.7 rejection. No changing the domain.
    for zone in KNOT_ZONES:
        i=next(i for i,r in enumerate(p.rows) if int(r['zone'])==zone);row,c=p.rows[i],p.comp[i];rho=10**float(row['logRho']);temp=float(row['temperature']);Z=c.Z
        knots[i]=(zone,rho,temp,Z)
        for knot in KNOTS:
            for x in (knot-KNOT_DX,knot,knot+KNOT_DX):
                try:confirm_support(ref,rho,temp,x,Z)
                except ValueError as exc:
                    if knot!=.7 or x!=knot+KNOT_DX:raise
                    rejected.append(dict(zone=zone,X=x,error=str(exc)));continue
                if knot==.7 and x>knot:raise ValueError('strict upper-X negative no longer rejected')
                request_direct(requests,i,rho,temp,x,Z,f,w);native_poly(requests,i,rho,temp,x,Z,f,w)
    if len(rejected)!=3:raise ValueError('frozen knot reject count changed')
    actual,native_identity=native_states(driver,requests)
    comparisons=[]
    for i,(rho,temp,X,Z) in coords.items():
        c=confirm_support(ref,rho,temp,X,Z);le,ld=analytic_energy(ref,rho,temp,c);pe,pd=calculate_polynomial(actual,i,X,Z)
        direct,zonly=direct_derivatives(actual,i,X,Z,DX)
        polyfd=(calculate_polynomial(actual,i,X+DX,Z)[0]-calculate_polynomial(actual,i,X-DX,Z)[0])/(2*DX)
        v=decomposition(ld,pd,zonly,direct)
        v.update(zone=int(p.rows[i]['zone']),local_native_poly_relative=rel(ld,pd),poly_fd_relative=rel(pd,polyfd),local_native_poly_energy_relative=rel(le,pe),
                 direct_native=direct,local=ld,native_poly=pd,native_zonly=zonly)
        comparisons.append(v)
    knot_results=[]
    for i,(zone,rho,temp,Z) in knots.items():
        for k in KNOTS:
            xm=k-KNOT_DX;xp=k+KNOT_DX
            em,dm=calculate_polynomial(actual,i,xm,Z);e,d=calculate_polynomial(actual,i,k,Z)
            le,ld=analytic_energy(ref,rho,temp,confirm_support(ref,rho,temp,k,Z));v=dict(zone=zone,X=k,local_native_poly_relative=rel(ld,d),local_native_poly_energy_relative=rel(le,e),left_fd_relative=rel((e-em)/KNOT_DX,d),left_near_relative=rel(dm,d))
            if k<.7:
                ep,dp=calculate_polynomial(actual,i,xp,Z);xs=np.arange(10)/10;j=int(np.searchsorted(xs,k,side='left'))
                er,dr=calculate_polynomial(actual,i,k,Z,j+1)
                _,ldm=analytic_energy(ref,rho,temp,confirm_support(ref,rho,temp,xm,Z));_,ldp=analytic_energy(ref,rho,temp,confirm_support(ref,rho,temp,xp,Z))
                v.update(exact_knot_left_right_energy=rel(e,er),exact_knot_left_right_derivative=rel(d,dr),right_fd_relative=rel((ep-e)/KNOT_DX,d),right_near_relative=rel(dp,d),
                         local_near_native_poly=max(rel(ldm,dm),rel(ldp,dp)),native_direct_derivative=direct_derivatives(actual,i,k,Z,KNOT_DX)[0],source_poly_derivative=d)
            else:
                _,ldm=analytic_energy(ref,rho,temp,confirm_support(ref,rho,temp,xm,Z));v['local_near_native_poly']=rel(ldm,dm)
            knot_results.append(v)
    maxfield=lambda rows,key:max(abs(r[key]) for r in rows if key in r)
    fields=[k for k in comparisons[0] if k!='zone']
    summary={k:interval([a[k] for a in comparisons]) for k in fields}
    gates=dict(local_qt_parity=max(maxfield(comparisons,'local_native_poly_relative'),maxfield(knot_results,'local_native_poly_relative'),maxfield(knot_results,'local_near_native_poly'))<=LOCAL_QT_TOL,
               original_polynomial_derivative_fd=maxfield(comparisons,'poly_fd_relative')<=POLYNOMIAL_FD_TOL,
               exact_interior_knot_continuity=max(maxfield(knot_results,'exact_knot_left_right_energy'),maxfield(knot_results,'exact_knot_left_right_derivative'))<=KNOT_CONTINUITY_TOL,
               knot_one_sided_fd=max(maxfield(knot_results,'left_fd_relative'),maxfield(knot_results,'right_fd_relative'))<=KNOT_FD_TOL,
               knot_near_derivatives=max(maxfield(knot_results,'left_near_relative'),maxfield(knot_results,'right_near_relative'))<=KNOT_NEAR_TOL,
               original_table_direct_native_gate=maxfield(comparisons,'total')<=TABLE_NATIVE_TOL)
    # Retain original failure, never replace it with the localization metric.
    if maxfield(comparisons,'closure')>1e-14:raise ValueError('additive derivative discrepancy failed')
    output=dict(scope='same numerical source composition only; native node polynomial vs sparse local Q/T and direct target mixture; no physical or evolving EOS route',
                profile_sha256=PROFILE_SHA,zones_sha256=ZONES_SHA,source_grid_sha256=GRID_SHA,source_grid_repeat=repeat,common_count=len(common),common_sha256=ADMISSION[STEPS[0]][1],native_states=len(actual),native_identity_max=native_identity,
                actual_step=DX,knot_step=KNOT_DX,knot_zones=KNOT_ZONES,knot_rejections=rejected,thresholds=dict(local_qt=LOCAL_QT_TOL,polynomial_fd=POLYNOMIAL_FD_TOL,knot_continuity=KNOT_CONTINUITY_TOL,knot_fd=KNOT_FD_TOL,knot_near=KNOT_NEAR_TOL,original_table_direct=TABLE_NATIVE_TOL),
                gates={k:bool(v) for k,v in gates.items()},summary=summary,per_zone=comparisons,knot_results=knot_results)
    report.write_text(json.dumps(output,indent=2,sort_keys=True,allow_nan=False)+'\n')


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    for n in ('new','old','profile','driver','grid','author_archive','author','report'):a.add_argument('--'+n.replace('_','-'),dest=n,type=Path,required=True)
    verify(**vars(a.parse_args()))
