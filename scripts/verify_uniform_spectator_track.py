"""Independent shooting and Radau control for opt-in uniform spectators.

Manufactured n=1.5 fully convective hot sphere, not a calibrated star. The
oracle uses a dimensionless Lane-Emden IVP, scalar roots and quadrature;
it does not call the production mass-coordinate BVP or energy ledger.
"""
from dataclasses import dataclass
from importlib.resources import files
import json
import math

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

from stel_evo.hydrogen import Abundances, SpectatorIsotope
from stel_evo.microphysics import G_CGS,K_B_CGS,M_U_CGS,ConstantOpacity
from stel_evo.mass_structure import MassBoundary,solve_mass_structure
from stel_evo.structure import Scales
from stel_evo.evolution import initialize,advance

DATA=json.loads(files("stel_evo").joinpath("hydrogen_rates.json").read_text())
ISOTOPES=DATA["isotopes"]
NAMES=[i["name"] for i in ISOTOPES]
AA=np.array([i["A"] for i in ISOTOPES])
ZZ=np.array([i["Z"] for i in ISOTOPES])
MM=np.array([i["atomic_mass_excess_mev"] for i in ISOTOPES])
REACTIONS=DATA["reactions"]
MEV_PER_MOL=1.602176634e-6*6.02214076e23
N=1.5
XI0=1e-6
SOURCE="MESA 26.4.1 chem/data/isotopes.data"
NE=SpectatorIsotope("ne20",20,10,-7.041931310,.01,SOURCE)
FE=SpectatorIsotope("fe56",56,26,-60.605352000,.01,SOURCE)
SPECTATORS=(NE,FE)
ACTIVE={"p":.7,"he4":.27,"c12":.003,"n14":.001,"o16":.006}


def lane_emden():
    # v=-xi² theta'; mass integral independent of BVP.
    def rhs(xi,h):
        theta,v=h
        return (-v/xi**2,xi**2*theta**N)
    start=(1-XI0**2/6+N*XI0**4/120, XI0**3/3-N*XI0**5/30)
    sol=solve_ivp(rhs,(XI0,3.),start,method="DOP853",dense_output=True,
                  rtol=2e-13,atol=2e-15,max_step=.025)
    if not sol.success:
        raise RuntimeError("independent Lane-Emden solve failed")
    return sol.sol


def _mu(x):
    # Independently sum particle count using explicit reservoir.
    return 1/(sum(float((z+1)*v/a) for z,v,a in zip(ZZ,x,AA))
              +11*.01/20+27*.01/56)


@dataclass(frozen=True)
class ShootingProfile:
    lane: object
    xi_boundary: float
    rho_c: float
    t_c: float
    radius_scale: float
    mass_scale: float
    mu: float

    def xi_at(self,mass):
        return brentq(lambda xi:self.mass_scale*self.lane(xi)[1]-mass,
                      XI0,self.xi_boundary,xtol=3e-14)

    def sample(self,mass):
        theta=float(self.lane(self.xi_at(mass))[0])
        return self.rho_c*theta**N,self.t_c*theta

    @property
    def radius(self):
        return self.radius_scale*self.xi_boundary

    def total_energy(self):
        # Integrate U and Omega separately over the reference volume.
        def integrands(xi):
            theta,v=self.lane(xi)
            dm=self.mass_scale*xi**2*theta**N
            thermal=1.5*K_B_CGS*self.t_c*theta/(M_U_CGS*self.mu)
            gravity=-G_CGS*self.mass_scale*v/(self.radius_scale*xi)
            return thermal*dm,gravity*dm
        return sum(quad(lambda xi:integrands(xi)[i],XI0,self.xi_boundary,
                        epsabs=0,epsrel=2e-12)[0] for i in (0,1))


def fixed_mass_profile(lane,x,boundary):
    mu=_mu(x)
    def profile(xi):
        theta=float(lane(xi)[0])
        tc=boundary.temperature_k/theta
        rhob=boundary.pressure_cgs*mu*M_U_CGS/(K_B_CGS*boundary.temperature_k)
        rhoc=rhob/theta**N
        scale=math.sqrt((N+1)*K_B_CGS*tc/(4*math.pi*G_CGS*mu*M_U_CGS*rhoc))
        return ShootingProfile(lane,xi,rhoc,tc,scale,4*math.pi*rhoc*scale**3,mu)
    def match(xi):
        p=profile(xi)
        return p.mass_scale*lane(xi)[1]/boundary.mass_g-1
    return profile(brentq(match,.1,3.,xtol=3e-14))


def fixture(lane):
    a=Abundances.from_mass_fractions(ACTIVE,spectators=SPECTATORS)
    rho0,t0=100.,15e6
    mu=_mu(a.X)
    p0=rho0*K_B_CGS*t0/(M_U_CGS*mu)
    scale=math.sqrt((N+1)*p0/(4*math.pi*G_CGS*rho0**2))
    theta,v=lane(1.5)
    mass=4*math.pi*rho0*scale**3*v
    b=MassBoundary(mass,p0*theta**(N+1),t0*theta)
    return a,b,Scales(rho0,t0,10.),ConstantOpacity(1e4)


def radau_burn(rho,temp,x,dt):
    # Bare Reaclib expansion independent of production coefficient evaluator.
    t9=temp/1e9
    rates=[sum(math.exp(a+b/t9+c/t9**(1/3)+d*t9**(1/3)+e*t9+f*t9**(5/3)+g*math.log(t9))
               for a,b,c,d,e,f,g in (rs["a"] for rs in row["sets"]))
           for row in REACTIONS]
    reactants=[[NAMES.index(n) for n in row["reactants"]] for row in REACTIONS]
    products=[[NAMES.index(n) for n in row["products"]] for row in REACTIONS]
    q=np.array([sum(MM[i] for i in r)-sum(MM[i] for i in p)
                for r,p in zip(reactants,products)])
    nu=np.array([row["neutrino_mev"] for row in REACTIONS])
    def rhs(_,state):
        y=state[:len(AA)]
        ye=sum(float(z*v) for z,v in zip(ZZ,y))+10*.01/20+26*.01/56
        dy=np.zeros(len(AA)); flux=[]
        for rate,row,r,p in zip(rates,REACTIONS,reactants,products):
            v=rate*rho**(len(r)-1)
            if row["weak"]=="capture":
                v*=rho*ye
            for i in r:
                v*=y[i]
            for i in set(r):
                v/=math.factorial(r.count(i))
            for i in r:
                dy[i]-=v
            for i in p:
                dy[i]+=v
            flux.append(v)
        return np.r_[dy,flux]
    sol=solve_ivp(rhs,(0,dt),np.r_[np.asarray(x)/AA,np.zeros(len(REACTIONS))],
                  method="Radau",rtol=2e-11,atol=2e-25)
    if not sol.success:
        raise RuntimeError("independent Radau burn failed")
    end=sol.y[:,-1]
    return end[:len(AA)]*AA,float(q@end[len(AA):]*MEV_PER_MOL),float(nu@end[len(AA):]*MEV_PER_MOL)


def reference_step(lane,x,boundary,shells,dt):
    old=fixed_mass_profile(lane,x,boundary)
    masses=boundary.mass_g*(np.arange(shells)+.5)/shells
    old_states=np.array([old.sample(m) for m in masses])
    trial=np.asarray(x)
    for _ in range(20):
        solved=fixed_mass_profile(lane,trial,boundary)
        states=.5*(old_states+np.array([solved.sample(m) for m in masses]))
        burns=[radau_burn(rho,t,x,dt) for rho,t in states]
        updated=np.mean([b[0] for b in burns],axis=0)
        if np.max(abs(updated-trial))<1e-13:
            final=fixed_mass_profile(lane,updated,boundary)
            gross=boundary.mass_g*np.mean([b[1] for b in burns])
            nu=boundary.mass_g*np.mean([b[2] for b in burns])
            du=final.total_energy()-old.total_energy()
            work=boundary.pressure_cgs*4*math.pi/3*(final.radius**3-old.radius**3)
            luminosity=(gross-nu-du-work)/dt
            return updated,final,gross,nu,luminosity
        trial=updated
    raise RuntimeError("independent coupling iteration failed")


def compare(shells=2,dt=1e12,steps=1):
    if not isinstance(steps,int) or steps<1:
        raise ValueError("positive step count required")
    lane=lane_emden()
    a,b,s,opacity=fixture(lane)
    p=solve_mass_structure(b,s,a,opacity,lambda _:10.,tolerance=1e-6,points=401)
    state=initialize(b,s,a,opacity,shells=shells,screening="none",initial_profile=p,
                     tolerance=1e-6,points=401,research_uniform_spectators=True)
    expected=fixed_mass_profile(lane,a.X,b)
    step=state
    x=np.asarray(a.X)
    actual_gross=actual_nu=ref_gross=ref_nu=emitted=ref_emitted=0.
    max_energy_residual=0.
    for _ in range(steps):
        step=advance(step,b,s,opacity,dt,screening="none",tolerance=1e-6,
                     points=401,iteration_tolerance=1e-8)
        x,ref,gross,nu,lum=reference_step(lane,x,b,shells,dt)
        actual_gross+=step.energy.nuclear_erg
        actual_nu+=step.energy.neutrino_erg
        emitted+=step.energy.emitted_erg
        ref_emitted+=lum*dt
        ref_gross+=gross
        ref_nu+=nu
        max_energy_residual=max(max_energy_residual,step.energy.relative_residual)
        if not np.all(step.profile.convective):
            raise RuntimeError("reduced reference requires fully convective model")
    if not np.all(state.profile.convective):
        raise RuntimeError("initial model is not fully convective")
    return state,step,{"initial_radius_relative":abs(state.profile.radius_surface_cm/expected.radius-1),
                       "initial_temperature_relative":abs(state.profile.temperature_k[0]/expected.t_c-1),
                       "final_radius_relative":abs(step.profile.radius_surface_cm/ref.radius-1),
                       "final_temperature_relative":abs(step.profile.temperature_k[0]/ref.t_c-1),
                       "final_density_relative":abs(step.profile.density_cgs[0]/ref.rho_c-1),
                       "abundance_absolute":float(np.max(np.abs(step.shell_mass_fractions-x))),
                       "gross_relative":abs(actual_gross/ref_gross-1),
                       "neutrino_relative":abs(actual_nu/ref_nu-1),
                       "luminosity_relative":abs(step.profile.surface_luminosity/lum-1),
                       "emitted_relative":abs(emitted/ref_emitted-1),
                       "mean_luminosity_erg_s":emitted/(dt*steps),
                       "first_law_residual":max_energy_residual,
                       "hydrogen_change":step.central_hydrogen-state.central_hydrogen,
                       "mass_g":b.mass_g,"shells":shells,"steps":steps,"duration_s":dt*steps,
                       "radius_cm":step.profile.radius_surface_cm,
                       "luminosity_erg_s":step.profile.surface_luminosity}


if __name__=="__main__":
    import argparse
    ap=argparse.ArgumentParser()
    ap.add_argument("--shells",type=int,nargs="+",default=[2,4])
    ap.add_argument("--duration",type=float,default=1e12,help="total track duration in seconds")
    ap.add_argument("--steps",type=int,nargs="+",default=[1])
    args=ap.parse_args()
    for shells in args.shells:
        for steps in args.steps:
            _,_,report=compare(shells,args.duration/steps,steps)
            print(json.dumps(report),flush=True)
