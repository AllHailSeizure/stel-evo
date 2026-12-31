"""Independent gas-only fully-ionized Fermi n=1.5 reduced track control.

The oracle uses adaptive phase-space quadrature, Lane-Emden shooting,
independently integrated Radau rates, and volume energy quadrature. No
production inversion or BVP/ledger is used by the oracle. Bare rate graph,
fixed manufactured truncated boundary and uniform fully convective mixing
are chosen to match the research solver only, not a modeled real star.
"""
import argparse
from dataclasses import dataclass
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

from stel_evo.hydrogen import Abundances
from stel_evo.microphysics import G_CGS,K_B_CGS,M_U_CGS,ConstantOpacity
from stel_evo.mass_structure import MassBoundary,solve_mass_structure
from stel_evo.structure import Scales
from stel_evo.evolution import initialize,advance,make_checkpoint,restore_checkpoint
from stel_evo.ionization_reference import H_CGS,M_E_CGS,_fermi_integrals
from verify_uniform_spectator_track import (lane_emden,N,XI0,AA,ZZ,ACTIVE,SPECTATORS,radau_burn)


def particle_counts(x):
    yi=sum(float(v/a) for v,a in zip(x,AA))+sum(sp.X/sp.A for sp in SPECTATORS)
    ye=sum(float(v*z/a) for v,z,a in zip(x,ZZ,AA))+sum(sp.X*sp.Z/sp.A for sp in SPECTATORS)
    return yi,ye


def electron_scale(t):
    return 2*(math.sqrt(2*math.pi*M_E_CGS*K_B_CGS*t)/H_CGS)**3


def direct_pressure(rho,t,x):
    yi,ye=particle_counts(x)
    ns=electron_scale(t); nb=rho/M_U_CGS; kt=K_B_CGS*t
    eta=brentq(lambda v:ns*_fermi_integrals(v)[1]/(nb*ye)-1.,-50,3,xtol=1e-13)
    return ns*kt*_fermi_integrals(eta)[2]+nb*kt*yi


def direct_density(p,t,x):
    # Independent rho root using direct particle pressure, not production
    # eta inversion; valid only for chosen manufactured hot boundary.
    return brentq(lambda rho:direct_pressure(rho,t,x)/p-1.,1.,200.,xtol=1e-11)


@dataclass(frozen=True)
class Profile:
    lane: object
    xi_boundary: float
    rho_c: float
    t_c: float
    p_c: float
    radius_scale: float
    mass_scale: float

    def sample(self,mass):
        xi=brentq(lambda x:self.mass_scale*self.lane(x)[1]-mass,XI0,self.xi_boundary,xtol=3e-14)
        theta=float(self.lane(xi)[0]); return self.rho_c*theta**N,self.t_c*theta

    @property
    def radius(self): return self.radius_scale*self.xi_boundary

    def total_energy(self):
        def integrands(xi):
            theta,v=self.lane(xi)
            dm=self.mass_scale*xi**2*theta**N
            u=1.5*self.p_c/self.rho_c*theta
            gravity=-G_CGS*self.mass_scale*v/(self.radius_scale*xi)
            return u*dm,gravity*dm
        return sum(quad(lambda xi:integrands(xi)[i],XI0,self.xi_boundary,epsabs=0,epsrel=2e-12)[0] for i in (0,1))


def fixed_mass_profile(lane,x,b):
    rho_b=direct_density(b.pressure_cgs,b.temperature_k,x)
    def build(xi):
        theta=float(lane(xi)[0])
        rc=rho_b/theta**N;tc=b.temperature_k/theta;pc=b.pressure_cgs/theta**(N+1)
        a=math.sqrt((N+1)*pc/(4*math.pi*G_CGS*rc**2))
        return Profile(lane,xi,rc,tc,pc,a,4*math.pi*rc*a**3)
    def match(xi): return build(xi).mass_scale*lane(xi)[1]/b.mass_g-1
    return build(brentq(match,.1,3.,xtol=3e-14))


def fixture(lane):
    c=Abundances.from_mass_fractions(ACTIVE,spectators=SPECTATORS)
    r,t=100.,15e6;p=direct_pressure(r,t,c.X)
    a=math.sqrt((N+1)*p/(4*math.pi*G_CGS*r*r));theta,v=lane(1.5)
    mass=4*math.pi*r*a**3*v
    return c,MassBoundary(mass,p*theta**(N+1),t*theta),Scales(r,t,10.),ConstantOpacity(1e4)


def reference_step(lane,x,b,shells,dt):
    old=fixed_mass_profile(lane,x,b)
    masses=b.mass_g*(np.arange(shells)+.5)/shells
    old_states=np.array([old.sample(m) for m in masses]);trial=np.asarray(x)
    for _ in range(20):
        solved=fixed_mass_profile(lane,trial,b)
        states=.5*(old_states+np.array([solved.sample(m) for m in masses]))
        burns=[radau_burn(rho,t,x,dt) for rho,t in states]
        updated=np.mean([v[0] for v in burns],axis=0)
        if np.max(abs(updated-trial))<1e-13:
            final=fixed_mass_profile(lane,updated,b)
            gross=b.mass_g*np.mean([v[1] for v in burns]);nu=b.mass_g*np.mean([v[2] for v in burns])
            work=b.pressure_cgs*4*math.pi/3*(final.radius**3-old.radius**3)
            lum=(gross-nu-(final.total_energy()-old.total_energy())-work)/dt
            return updated,final,gross,nu,lum
        trial=updated
    raise RuntimeError('reference coupled iteration failed')


def compare(shells=2,dt=1e12,steps=2):
    if type(steps) is not int or steps<1: raise ValueError('positive integer steps required')
    lane=lane_emden();c,b,s,opacity=fixture(lane)
    p=solve_mass_structure(b,s,c,opacity,lambda _:10.,eos='research_fermi_gas',tolerance=1e-6,points=401)
    state=initialize(b,s,c,opacity,shells=shells,screening='none',initial_profile=p,eos='research_fermi_gas',
                     tolerance=1e-6,points=401,research_uniform_spectators=True)
    expected=fixed_mass_profile(lane,c.X,b);step=state;x=np.asarray(c.X)
    g=n=e=rg=rn=re=mx=0.
    if not np.all(state.profile.convective):raise RuntimeError('initial model not fully convective')
    for j in range(steps):
        step=advance(step,b,s,opacity,dt,screening='none',tolerance=1e-6,points=401,iteration_tolerance=1e-8)
        x,ref,gross,nu,lum=reference_step(lane,x,b,shells,dt)
        g+=step.energy.nuclear_erg;n+=step.energy.neutrino_erg;e+=step.energy.emitted_erg
        rg+=gross;rn+=nu;re+=lum*dt;mx=max(mx,step.energy.relative_residual)
        if not np.all(step.profile.convective):raise RuntimeError('evolving model not fully convective')
        if j==0:
            step=restore_checkpoint(make_checkpoint(step,'hot-fermi-research-v1'),'hot-fermi-research-v1')
    return state,step,dict(shells=shells,steps=steps,duration_s=dt*steps,mass_g=b.mass_g,
        initial_radius_relative=abs(state.profile.radius_surface_cm/expected.radius-1),
        initial_central_temperature_relative=abs(state.profile.temperature_k[0]/expected.t_c-1),
        final_radius_relative=abs(step.profile.radius_surface_cm/ref.radius-1),
        final_temperature_relative=abs(step.profile.temperature_k[0]/ref.t_c-1),
        final_density_relative=abs(step.profile.density_cgs[0]/ref.rho_c-1),
        abundance_absolute=float(np.max(abs(step.shell_mass_fractions-x))),
        cumulative_nuclear_relative=abs(g/rg-1),cumulative_neutrino_relative=abs(n/rn-1),
        cumulative_emitted_relative=abs(e/re-1),last_interval_luminosity_relative=abs(step.profile.surface_luminosity/lum-1),
        max_first_law_relative=mx,hydrogen_change=step.central_hydrogen-state.central_hydrogen,
        mean_luminosity_erg_s=e/(dt*steps),radius_cm=step.profile.radius_surface_cm,
        central_temperature_k=step.profile.temperature_k[0],central_density_cgs=step.profile.density_cgs[0],
        final_hydrogen=step.central_hydrogen,spectator_fraction=.02,checkpoint_restarted=True)


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--shells',type=int,default=2);ap.add_argument('--dt',type=float,default=1e12)
    ap.add_argument('--steps',type=int,default=2);ap.add_argument('--output',type=Path,required=True)
    args=ap.parse_args();_,_,r=compare(args.shells,args.dt,args.steps)
    args.output.write_text(json.dumps(r,indent=2,allow_nan=False)+'\n',encoding='utf-8');print(r)
