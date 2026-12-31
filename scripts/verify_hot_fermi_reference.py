"""Independent thermodynamic and composition controls for hot Fermi EOS."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from stel_evo.fully_ionized_reference import (evaluate_hot_fermi,fermi_moments,
                                             invert_hot_fermi_pressure)
from stel_evo.hydrogen import Abundances,SpectatorIsotope
from stel_evo.ionization_reference import _fermi_integrals,H_CGS,M_E_CGS
from stel_evo.microphysics import A_RAD_CGS,K_B_CGS,M_U_CGS


def sample_compositions():
    # Manufactured isotope inventory, not a measured solar mixture.
    sp=SpectatorIsotope('ne20',20,10,-7.04,.02,'manufactured fixed spectator control')
    return {"hydrogen":Abundances.from_mass_fractions({'p':1.}),
            "helium":Abundances.from_mass_fractions({'he4':1.}),
            "hhe":Abundances.from_mass_fractions({'p':.7,'he4':.3}),
            "hhe_cno":Abundances.from_mass_fractions({'p':.7,'he4':.28,'c12':.005,'n14':.005,'o16':.01}),
            "hhe_ne":Abundances.from_mass_fractions({'p':.7,'he4':.28},spectators=(sp,))}


def direct_pressure(rho,t,c,*,radiation):
    """Independent adaptive quadrature root at fixed number density."""
    kb=K_B_CGS; mu=M_U_CGS; kt=kb*t
    yi=1/c.mu-c.electron_fraction
    ne=rho/mu*c.electron_fraction
    nscale=2*(math.sqrt(2*math.pi*M_E_CGS*kt)/H_CGS)**3
    eta=brentq(lambda v:nscale*_fermi_integrals(v)[1]/ne-1.,-50,3,xtol=1e-13)
    pi=rho/mu*yi*kt
    pe=nscale*kt*_fermi_integrals(eta)[2]
    pr=A_RAD_CGS*t**4/3 if radiation else 0.
    return pi+pe+pr,(1.5*(pi+pe)+3*pr)/rho


def compare_cms_hot(archive):
    # The optional external source was separately pinned in the CMS audit.
    from verify_cms_eos_reference import load_archive,exact_row,state_from_row,ARCHIVE_SHA256
    grids=load_archive(archive)
    comps={"H":Abundances.from_mass_fractions({"p":1.}),
           "He":Abundances.from_mass_fractions({"he4":1.}),
           "Y275":Abundances.from_mass_fractions({"p":.725,"he4":.275})}
    out=[]
    for name,c in comps.items():
        for lr in (0.,1.,2.):
            for lt in (6.75,7.,7.55):
                rho,t=10**lr,10**lt
                q=exact_row(grids[name],lt,lr)
                raw=state_from_row(q,radiation=True)
                f=evaluate_hot_fermi(rho,t,c,radiation=True)
                ideal=rho*K_B_CGS*t/(c.mu*M_U_CGS)+A_RAD_CGS*t**4/3
                out.append(dict(composition=name,logrho=lr,logT=lt,
                    fermi_pressure_relative=f.pressure_cgs/raw["pressure_cgs"]-1,
                    classical_pressure_relative=ideal/raw["pressure_cgs"]-1,
                    fermi_gamma1_absolute=f.gamma1-raw["gamma1"],
                    fermi_nabla_ad_absolute=f.nabla_ad-raw["nabla_ad"]))
    return dict(scope="source model diagnostic, not matched EOS; radiation added to matter-only source",
                archive_sha256=ARCHIVE_SHA256,controls=out)


def make_report():
    moments=[]
    for eta in np.linspace(-50.,3.,107):
        e=np.array(fermi_moments(eta))/np.array(_fermi_integrals(eta))-1
        moments.append(float(np.max(abs(e))))
    grid=[]
    h=2e-5
    for name,c in sample_compositions().items():
        for rho in (2.,20.,100.,190.):
            for t in (6e6,15e6,30e6,39e6):
                for rad in (False,True):
                    def f(r,T): return evaluate_hot_fermi(r,T,c,radiation=rad)
                    s=f(rho,t)
                    p,u=direct_pressure(rho,t,c,radiation=rad)
                    a,b,j,k=f(rho*math.exp(h),t),f(rho*math.exp(-h),t),f(rho,t*math.exp(h)),f(rho,t*math.exp(-h))
                    pressure=s.pressure_cgs
                    row=dict(composition=name,rho=rho,temperature=t,radiation=rad,
                        direct_pressure_relative=abs(pressure/p-1),direct_energy_relative=abs(s.internal_energy_erg_g/u-1),
                        inversion_relative=abs(invert_hot_fermi_pressure(pressure,t,c,radiation=rad)/rho-1),
                        charge_neutrality_relative=s.charge_neutrality_relative_residual,
                        chi_rho_absolute=abs(math.log(a.pressure_cgs/b.pressure_cgs)/(2*h)-s.chi_rho),
                        chi_t_absolute=abs(math.log(j.pressure_cgs/k.pressure_cgs)/(2*h)-s.chi_t),
                        helmholtz_pressure_relative=abs(rho*(a.helmholtz_erg_g-b.helmholtz_erg_g)/(2*h*pressure)-1),
                        helmholtz_entropy_relative=abs(-(j.helmholtz_erg_g-k.helmholtz_erg_g)/(2*h*t*s.entropy_erg_g_k)-1),
                        cv_relative=abs((j.internal_energy_erg_g-k.internal_energy_erg_g)/(2*h*t*s.cv_erg_g_k)-1),
                        maxwell_scaled=abs((a.internal_energy_erg_g-b.internal_energy_erg_g)/(2*h)-pressure/rho*(1-s.chi_t))/(pressure/rho),
                        gamma1=s.gamma1,nabla_ad=s.nabla_ad,
                        photon_pressure_fraction=(pressure-s.gas_pressure_cgs)/pressure,
                        electron_pressure_over_classical=s.electron_pressure_cgs/(rho/M_U_CGS*c.electron_fraction*K_B_CGS*t))
                    # Isentropic strain: move rho and use the stated Gamma3/T slope.
                    ap=f(rho*math.exp(h),t*math.exp(h*s.gamma3_minus_one))
                    am=f(rho*math.exp(-h),t*math.exp(-h*s.gamma3_minus_one))
                    row['gamma1_isentropic_relative']=abs(math.log(ap.pressure_cgs/am.pressure_cgs)/(2*h*s.gamma1)-1)
                    row['entropy_const_scaled']=abs((ap.entropy_erg_g_k-am.entropy_erg_g_k)/(2*h*s.entropy_erg_g_k))
                    grid.append(row)
    composition=[]
    # Independent chemical-potential and pressure derivative at constant rho,T
    # for thermal-energy convention; H->He exchange holds baryonic mass fixed.
    for rho in (2.,100.,190.):
        for t in (6e6,15e6,39e6):
            for rad in (False,True):
                sp=sample_compositions()['hhe_ne'].spectators
                def c(dx): return Abundances.from_mass_fractions({'p':.7+dx,'he4':.28-dx},spectators=sp)
                def f(dx):return evaluate_hot_fermi(rho,t,c(dx),radiation=rad)
                s=f(0.); a,b=f(h),f(-h)
                kt=K_B_CGS*t;nb=rho/M_U_CGS
                fug_h=nb*.7*(H_CGS/math.sqrt(2*math.pi*M_U_CGS*kt))**3
                fug_he=nb*.28/4*(H_CGS/math.sqrt(2*math.pi*4*M_U_CGS*kt))**3
                dF=kt/M_U_CGS*(math.log(fug_h)-math.log(fug_he)/4+.5*s.electron_eta)
                fm,fh,_=_fermi_integrals(s.electron_eta)
                dP=nb*kt*(.75+.5*fh/fm)
                dU=1.5*dP/rho
                composition.append(dict(rho=rho,temperature=t,radiation=rad,
                    helmholtz_composition_relative=abs((a.helmholtz_erg_g-b.helmholtz_erg_g)/(2*h*dF)-1),
                    pressure_composition_relative=abs((a.pressure_cgs-b.pressure_cgs)/(2*h*dP)-1),
                    energy_composition_relative=abs((a.internal_energy_erg_g-b.internal_energy_erg_g)/(2*h*dU)-1),
                    spectator_fraction=.02))
    return dict(scope='numerical hot fully ionized research only; not validation of physical stellar ionization/Coulomb coverage',
                fermi_integral_probe_count=len(moments),fermi_integral_max_relative=max(moments),
                exact_isotope_controls=grid,composition_derivative_controls=composition)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True)
    p.add_argument('--cms-archive',type=Path);args=p.parse_args()
    report=make_report()
    if args.cms_archive is not None:
        report['cms_source_comparison']=compare_cms_hot(args.cms_archive)
    args.output.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n',encoding='utf-8')
