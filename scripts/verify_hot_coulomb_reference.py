"""Independent native-source and numerical audit, no production route."""
import argparse
from dataclasses import asdict
import json
import math
from pathlib import Path
import tempfile

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import expit

from stel_evo.coulomb_reference import (_electron_integrals,_excess_derivatives,_species,
    evaluate_hot_coulomb,positive_pair_chemical_screen,invert_hot_coulomb_pressure)
from stel_evo.hydrogen import Abundances
from stel_evo.ionization_reference import M_E_CGS
from stel_evo.microphysics import K_B_CGS,C_CGS
from verify_pc_eos_reference import (compile_drivers,cms_audit,excess_audit,exact_density,
    composition,SOURCE_SHA256)


def momentum(eta,t):
    # Independent direct momentum integral, different coordinate and adaptive rule.
    tau=K_B_CGS*t/(M_E_CGS*C_CGS*C_CGS)
    def energy(q):return 2*q*q/(math.sqrt(1+2*tau*q*q)+1)
    def occ(q):return math.exp(-min(eta,0.))*expit(eta-energy(q))
    def deriv(q):return occ(q)*expit(energy(q)-eta)
    norm=4/math.sqrt(math.pi)*math.exp(min(eta,0.))
    integrands=(lambda q:q*q*occ(q),lambda q:2/3*q**4*occ(q)/math.sqrt(1+2*tau*q*q),
                lambda q:q*q*energy(q)*occ(q),lambda q:q*q*deriv(q),lambda q:q*q*energy(q)*deriv(q))
    return np.array([norm*quad(fun,0,18,epsabs=1e-13,epsrel=2e-13)[0] for fun in integrands])


def total_comparison(q,s):
    attrs={'pressure':'pressure_cgs','energy':'internal_energy_erg_g','cv':'cv_erg_g_k','chi_rho':'chi_rho',
           'chi_t':'chi_t','gamma1':'gamma1','entropy':'entropy_erg_g_k'}
    return {k:getattr(q,a)/s[k]-1 for k,a in attrs.items()}


def compare_native(source,archive,compiler,args,cc):
    cms=[];mixed=[];pair=[]
    with tempfile.TemporaryDirectory(prefix='hot-coulomb-audit-') as temp:
        root=Path(temp);compile_drivers(root,source,compiler,args,cc)
        for row in cms_audit(root/'total',archive):
            x={'H':1.,'He':0.,'Y275':.725}[row['name']]
            a=Abundances.from_mass_fractions({'p':x,'he4':1-x});q=evaluate_hot_coulomb(row['rho'],row['t'],a,radiation=False)
            cms.append(dict(name=row['name'],rho=row['rho'],t=row['t'],native_relative=total_comparison(q,row['source']),
                            cms_pressure_relative=q.pressure_cgs/row['cms_pressure']-1,cms_gamma1_absolute=q.gamma1-row['cms_gamma1'],candidate=asdict(q)))
        for row in excess_audit(root/'excess'):
            a,y=composition(row['hydrogen']);r,t=row['rho'],row['t'];p1,p2=tuple(row['pair'][:2]),tuple(row['pair'][2:])
            q=evaluate_hot_coulomb(r,t,a,radiation=False)
            vals=[positive_pair_chemical_screen(r,t,a,pair1=p1,pair2=p2,step=h) for h in (1e-5,1e-6,1e-7)]
            pair.append(dict(hydrogen=row['hydrogen'],rho=r,t=t,pair=row['pair'],candidate_h=vals,source_h=row['source_h'],
                             step_variation=max(abs(np.array(vals)-vals[-1])),factor_relative=math.exp(vals[-1]-row['source_h'][-1])-1,
                             excess_free_energy_relative=q.excess_free_energy_per_baryon/row['excess_free_energy_per_baryon']-1))
            if p1==p2==(1,1):
                s=exact_density(root/'total',r,t,y)
                mixed.append(dict(hydrogen=row['hydrogen'],rho=r,t=t,native_relative=total_comparison(q,s),candidate=asdict(q)))
    return cms,mixed,pair


def verify_local():
    eta_errors=[]
    for eta in np.linspace(-45,12,39):
        for t in (5e6,15e6,40e6):
            raw=np.array(_electron_integrals(eta,t)[:5]);ref=momentum(eta,t)
            eta_errors.append(float(np.max(np.abs(raw/ref-1))))
    rows=[]
    for x in (.7,.5,.2,.05):
        a,_=composition(x);y=_species(a)
        for r,t in ((2.,6e6),(20.,10e6),(114.186,14.6307e6),(564.157,18.8223e6),(800.,25e6)):
            for rad in (False,True):
                ev=lambda rr,tt:evaluate_hot_coulomb(rr,tt,a,radiation=rad)
                q=ev(r,t);h=1e-4
                a1,b1=ev(r*math.exp(h),t),ev(r*math.exp(-h),t)
                c,d=ev(r,t*math.exp(h)),ev(r,t*math.exp(-h))
                pfd=r*(a1.helmholtz_erg_g-b1.helmholtz_erg_g)/(2*h)
                sfd=-(c.helmholtz_erg_g-d.helmholtz_erg_g)/(2*h*t)
                cvfd=(c.internal_energy_erg_g-d.internal_energy_erg_g)/(2*h*t)
                maxwell=r*(a1.internal_energy_erg_g-b1.internal_energy_erg_g)/(2*h*q.pressure_cgs)-(1-q.chi_t)
                xr=math.log(a1.pressure_cgs/b1.pressure_cgs)/(2*h);xt=math.log(c.pressure_cgs/d.pressure_cgs)/(2*h)
                # Isentropic derivative with independently solved temperature at displaced rho.
                def isentrope(rr):
                    tt=brentq(lambda v:ev(rr,t*math.exp(v)).entropy_erg_g_k/q.entropy_erg_g_k-1,-.001,.001,xtol=1e-13)
                    return ev(rr,t*math.exp(tt)).pressure_cgs
                g1=math.log(isentrope(r*math.exp(h))/isentrope(r*math.exp(-h)))/(2*h)
                inv=invert_hot_coulomb_pressure(q.pressure_cgs,t,a,radiation=rad)
                der0=np.array(_excess_derivatives(r,t,y,.001));der1=np.array(_excess_derivatives(r,t,y,.0005));der2=np.array(_excess_derivatives(r,t,y,.002))
                rows.append(dict(x=x,rho=r,t=t,radiation=rad,p_rel=pfd/q.pressure_cgs-1,s_rel=sfd/q.entropy_erg_g_k-1,
                    cv_rel=cvfd/q.cv_erg_g_k-1,maxwell_abs=maxwell,chi_rho_abs=xr-q.chi_rho,chi_t_abs=xt-q.chi_t,
                    gamma1_rel=g1/q.gamma1-1,pressure_inverse_rel=inv/r-1,
                    excess_stencil_max_abs=float(max(np.max(np.abs(der1-der0)),np.max(np.abs(der2-der0))))))
    return dict(eta_momentum_probe_count=len(eta_errors),max_momentum_relative_error=max(eta_errors),states=rows)


def main(source,archive,compiler,args,cc):
    local=verify_local();cms,mixed,pair=compare_native(source,archive,compiler,args,cc)
    if (len(local['states']),len(cms),len(mixed),len(pair))!=(40,45,24,120):
        raise ValueError('incomplete hot Coulomb control matrix')
    if local['max_momentum_relative_error']>1e-11:
        raise ValueError('relativistic momentum quadrature failed')
    for key in ('p_rel','s_rel','cv_rel','maxwell_abs','chi_rho_abs','chi_t_abs','gamma1_rel','excess_stencil_max_abs'):
        if max(abs(x[key]) for x in local['states'])>1e-7:
            raise ValueError(f'local Helmholtz numerical gate failed: {key}')
    if max(abs(x['pressure_inverse_rel']) for x in local['states'])>1e-9:
        raise ValueError('pressure inversion gate failed')
    for key in ('pressure','energy','cv','chi_rho','chi_t','gamma1'):
        if max(abs(x['native_relative'][key]) for x in (*cms,*mixed))>1e-3:
            raise ValueError(f'bounded native state comparison failed: {key}')
    # Source entropy includes its own ion/electron convention and is reported
    # separately. This is a numerical reference gate, not a stellar one.
    if (max(abs(x['factor_relative']) for x in pair)>1e-4
            or max(abs(x['candidate_h'][-1]-x['source_h'][-1]) for x in pair)>1e-4
            or max(abs(x['excess_free_energy_relative']) for x in pair)>1e-3
            or max(x['step_variation'] for x in pair)>1e-6):
        raise ValueError('native excess chemical-potential control failed')
    return dict(scope='bounded local independent Helmholtz candidate, not matched stellar evolution or rate route',
                pc_source_sha256=SOURCE_SHA256,local=local,cms_native=cms,mixed_native=mixed,screening_native=pair)


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('source',type=Path);ap.add_argument('cms_archive',type=Path)
    ap.add_argument('--compiler',default='gfortran');ap.add_argument('--compiler-arg',action='append',default=[])
    ap.add_argument('--cc',default='gcc');ap.add_argument('--output',type=Path,required=True);a=ap.parse_args()
    out=main(a.source,a.cms_archive,a.compiler,a.compiler_arg,a.cc)
    a.output.write_text(json.dumps(out,indent=2,allow_nan=False)+'\n',encoding='utf-8')
