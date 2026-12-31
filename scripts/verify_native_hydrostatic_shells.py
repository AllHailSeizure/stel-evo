"""Manufactured static self-gravitating isentropic Newtonian shell control."""
import math
import numpy as np
from scipy.integrate import quad

G=6.67430e-8
MSUN=1.98847e33
TOTAL_MASS=.001*MSUN
COUNTS=(3,6,12)
ISENTROPE_COUNTS=(17,33,65)
RHO_BOUNDS=(-.01,.05)
T_BOUND=.04
PRESSURE_TOL=1e-8
GRAVITY_TOL=1e-7
FINE_GLOBAL_TOL=1e-3
FINE_PROFILE_TOL=.05


def gravity(v):
    """Dimensionless exact Ω and ∂Ω/∂v; equal mass, independent volumes.

    Units: V0=M/rho0, R0=(3V0/4pi)**(1/3), E0=GM²/R0.
    These are finite constant-density shells, not point-mass layers.
    """
    v=np.asarray(v,dtype=float)
    if v.ndim!=1 or not len(v) or not np.isfinite(v).all() or min(v)<=0:raise ValueError('invalid shell volumes')
    n=len(v);dm=1/n;u0=0.;omega=0.;g=np.zeros(n)
    for j,vj in enumerate(v):
        u1=u0+vj;r0=u0**(1/3);r1=u1**(1/3);b=dm/vj;a=j*dm-b*u0
        d2=r1*r1-r0*r0;d5=r1**5-r0**5
        omega-=dm/vj*(1.5*a*d2+.6*b*d5)
        if j:g[:j]+=dm/vj*(a*(1/r0-1/r1)+.5*b*d2)
        invterm=u0*(1/r1-1/r0) if j else 0.
        g[j]+=dm/vj**2*(a*(.5*d2+invterm)+b*(d5/5-.5*u0*d2))
        u0=u1
    return omega,g


def independent_gravity(v):
    """Independent quadrature in mass fraction, with integrable center."""
    n=len(v);dm=1/n;u0=0.;omega=0.;g=np.zeros(n)
    for j,vj in enumerate(v):
        def fun(x):return (j*dm+dm*x)/(u0+x*vj)**(1/3)
        omega-=dm*quad(fun,0,1,epsabs=1e-12,epsrel=1e-12)[0]
        def derivative(x):return (j*dm+dm*x)/(u0+x*vj)**(4/3)
        if j:g[:j]+=dm/3*quad(derivative,0,1,epsabs=1e-12,epsrel=1e-12)[0]
        g[j]+=dm/3*quad(lambda x:x*derivative(x),0,1,epsabs=1e-12,epsrel=1e-12)[0]
        u0+=vj
    return omega,g

import argparse
import json
from pathlib import Path
from scipy.integrate import solve_ivp
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq, least_squares
from stel_evo.freeeos_mapping import FrozenFreeEosMixture
from verify_mesa_finite_core import Profile,ZONES_SHA
from verify_mesa_core_profile import PROFILE_SHA,PROBE_SHA,physical_abundance,verify_versions
from verify_mesa_builder_constraints import ARCHIVE_SHA256,MASS_SHA,authenticate
from verify_mesa_composition_energy import AUTHOR_PINS
from verify_native_mixed_pp import ZONE,NATIVE_CAP,NativeEOS,equilibrium_seed,relative

# Frozen independent numerical controls; not inferred from reference outputs.
ROOT_TOL=2e-13
CONTINUUM_TOL=1e-9
CENTRE_START=1e-5
CONTINUUM_REFINE_TOL=1e-5


class FixedEntropy:
    def __init__(self,driver,rho,temp,ab):
        self.eos=NativeEOS(driver);self.rho=rho;self.temp=temp;self.ab=ab
        self.mix=FrozenFreeEosMixture(ab);self.p0=self.eos.point(rho,temp,ab)
        self.s0=self.entropy(self.p0);self.pext=self.p0['pressure']
        self.v0=TOTAL_MASS/rho;self.r0=(3*self.v0/(4*math.pi))**(1/3)
        self.egrav=G*TOTAL_MASS**2/self.r0;self.beta=self.egrav/(self.v0*self.pext)
        self.e0=self.p0['energy'];self.max_entropy_error=0.
    def entropy(self,p):return self.mix.specific_to_baryonic(p['native']['entropy'])
    def point(self,z,t):
        if not RHO_BOUNDS[0]<=z<=RHO_BOUNDS[1] or not -T_BOUND<=t<=T_BOUND:raise ValueError('outside frozen manufactured local density/temperature bracket')
        return self.eos.point(self.rho*math.exp(z),self.temp*math.exp(t),self.ab)
    def residual(self,p):return (self.entropy(p)-self.s0)/self.s0
    def isentrope(self,z,independent=False):
        if independent:
            def f(t):return self.residual(self.point(z,t))
            lo,hi=-T_BOUND,T_BOUND
            if not f(lo)<=0<=f(hi):raise ValueError('source entropy root unsupported in frozen bracket')
            t=brentq(f,lo,hi,xtol=1e-14,rtol=1e-14);p=self.point(z,t)
        else:
            # Analytic local isentropic dlnT/dlnrho determined from source,
            # used as initial guess only; all accepted points use exact root.
            t=self.p0['native']['nabla_ad']*self.p0['native']['gamma1']*z
            for _ in range(12):
                p=self.point(z,t);res=self.residual(p)
                if abs(res)<=ROOT_TOL:break
                deriv=self.mix.specific_to_baryonic(p['native']['entropy_dlogt'])/self.s0
                if deriv<=0:raise ValueError('nonpositive native entropy derivative')
                t-=res/deriv
            else:raise ValueError('native entropy Newton iteration exceeded cap')
        err=abs(self.residual(p));self.max_entropy_error=max(self.max_entropy_error,err)
        if err>PRESSURE_TOL:raise ValueError('native entropy inversion failed')
        return dict(z=z,t=t,p=p['pressure']/self.pext,e=p['energy']/self.e0,gamma=p['native']['gamma1'],entropy_error=err)


def shell_control(driver,rho,temp,ab,n):
    s=FixedEntropy(driver,rho,temp,ab)
    def residual(z):
        v=np.exp(-z)/n;_,g=gravity(v);p=np.array([s.isentrope(float(q))['p'] for q in z]);return p-1-s.beta*g
    try:
        # Independently generated uniform-density weak-gravity seed.
        _,g0=gravity(np.ones(n)/n);z0=s.beta*g0/s.p0['native']['gamma1']
        if np.min(z0)<=RHO_BOUNDS[0] or np.max(z0)>=RHO_BOUNDS[1]:raise ValueError('independent uniform-density seed outside frozen bounds')
        sol=least_squares(residual,z0,bounds=RHO_BOUNDS,xtol=1e-12,ftol=1e-12,gtol=1e-12,max_nfev=30)
        z=sol.x;v=np.exp(-z)/n;omega,g=gravity(v);oi,gi=independent_gravity(v)
        pts=[s.isentrope(float(q)) for q in z];p=np.array([x['p'] for x in pts]);e=np.array([x['e'] for x in pts]);t=np.array([x['t'] for x in pts]);res=p-1-s.beta*g
        independent=[s.isentrope(float(q),independent=True) for q in z]
        independent_root=max(max(relative(a[k],b[k]) if k in ('p','e') else abs(a[k]-b[k]) for k in ('p','e','t')) for a,b in zip(pts,independent))
        grav_error=max(relative(omega,oi),max(relative(a,b) for a,b in zip(g,gi)))
        fd=[]
        for j in range(n):
            h=1e-5*v[j];a=v.copy();b=v.copy();a[j]+=h;b[j]-=h
            fd.append(relative((gravity(a)[0]-gravity(b)[0])/(2*h),g[j]))
        virial=3*float((p-1)@v)+s.beta*omega;virial_error=abs(virial)/abs(s.beta*omega)
        mass_error=float(np.max(abs(v*np.exp(z)*n-1)))
        # Independent central finite-difference thermodynamic identities on
        # the accepted native isentrope, with the same frozen EOS bounds.
        h=1e-5;gamma_fd=[];energy_fd=[]
        for q,pt in zip(z,independent):
            a=s.isentrope(float(q)-h,independent=True);b=s.isentrope(float(q)+h,independent=True)
            gamma_fd.append(relative(math.log(b['p']/a['p'])/(2*h),pt['gamma']))
            dedln=(b['e']-a['e'])*s.e0/(2*h)
            energy_fd.append(relative(dedln,pt['p']*s.pext/(rho*math.exp(float(q)))))
        independent_pressure=np.array([x['p'] for x in independent]);independent_res=float(np.max(abs(independent_pressure-1-s.beta*gi)))
        gates=dict(optimizer=bool(sol.success),pressure=bool(np.max(abs(res))<=PRESSURE_TOL),independent_pressure=independent_res<=PRESSURE_TOL,entropy=bool(s.max_entropy_error<=PRESSURE_TOL),gravity=grav_error<=GRAVITY_TOL,fd=max(fd)<=GRAVITY_TOL,virial=virial_error<=PRESSURE_TOL,mass=mass_error<=PRESSURE_TOL,independent_inversion=independent_root<=PRESSURE_TOL,thermodynamic_derivatives=max(gamma_fd+energy_fd)<=GRAVITY_TOL)
        gates={k:bool(v) for k,v in gates.items()}
        return dict(n=n,qualified=all(gates.values()),gates=gates,native_calls=s.eos.calls,iterations=sol.nfev,maximum_pressure_residual=float(np.max(abs(res))),independent_pressure_residual=independent_res,entropy_error=s.max_entropy_error,independent_root=independent_root,gravity_relative=grav_error,gravity_fd_relative=max(fd),virial_relative=virial_error,mass_relative=mass_error,gamma_fd_relative=max(gamma_fd),energy_fd_relative=max(energy_fd),
                    radius=float(np.sum(v)**(1/3)),omega=omega,internal_energy=float(e.mean()),pressure=p.tolist(),density_fraction=np.exp(z).tolist(),temperature_fraction=np.exp(t).tolist(),volume=v.tolist(),mass_midpoint=((np.arange(n)+.5)/n).tolist())
    except (RuntimeError,ValueError,FloatingPointError,OverflowError) as exc:
        return dict(n=n,qualified=False,rejection=str(exc),native_calls=s.eos.calls)


def continuous_control(driver,rho,temp,ab,n):
    s=FixedEntropy(driver,rho,temp,ab)
    try:
        zs=np.linspace(*RHO_BOUNDS,n);pts=[s.isentrope(float(z),independent=True) for z in zs];ps=np.array([p['p'] for p in pts]);es=np.array([p['e'] for p in pts])
        if min(np.diff(ps))<=0:raise ValueError('nonmonotone native isentrope pressure')
        z_of_p=PchipInterpolator(ps,zs,extrapolate=False);e_of_p=PchipInterpolator(ps,es,extrapolate=False)
        def state(p):
            if not ps[0]<=p<=ps[-1]:raise ValueError('continuous trajectory left strict native pressure support')
            return math.exp(float(z_of_p(p))),float(e_of_p(p))
        def shot(pc):
            dc,ec=state(pc);x0=CENTRE_START;mu0=dc*x0**3;pstart=pc-.5*s.beta*dc*dc*x0*x0
            def rhs(x,y):
                mu,p,omega,energy,virial=y;d,e=state(p);dm=3*x*x*d
                return [dm,-s.beta*mu*d/(x*x),-mu*dm/x,e*dm,3*x*x*(p-1)]
            def surface(_,y):return y[1]-1
            surface.terminal=True;surface.direction=-1
            init=[mu0,pstart,-.6*dc*dc*x0**5,ec*mu0,(pc-1)*x0**3]
            sol=solve_ivp(rhs,(x0,1.4),init,method='DOP853',rtol=CONTINUUM_TOL,atol=CONTINUUM_TOL*1e-2,max_step=.025,events=surface,dense_output=True)
            if not sol.success or len(sol.t_events[0])!=1:raise ValueError('continuous hydrostatic surface not found')
            return sol
        lo,hi=1+.25*s.beta,1+.75*s.beta
        pc=brentq(lambda p:shot(p).y[0,-1]-1,lo,hi,xtol=1e-12,rtol=1e-12);sol=shot(pc);mu,p,omega,e,virial=sol.y[:,-1]
        r=float(sol.t[-1]);surface_error=abs(p-1);mass_error=abs(mu-1);virial_error=abs(3*virial+s.beta*omega)/abs(s.beta*omega)
        mids={str(k):[float(sol.sol(brentq(lambda x:sol.sol(x)[0]-m,CENTRE_START,r,xtol=1e-12))[1]) for m in (np.arange(k)+.5)/k] for k in COUNTS}
        # Independently evaluate actual source midpoints between each frozen
        # isentrope node to assess the pressure-inversion interpolation.
        interpolation=max(abs(float(z_of_p(s.isentrope(float(z),independent=True)['p']))-z) for z in (zs[:-1]+zs[1:])/2)
        gates=dict(mass=bool(mass_error<=PRESSURE_TOL),surface=bool(surface_error<=PRESSURE_TOL),virial=bool(virial_error<=PRESSURE_TOL),entropy=bool(s.max_entropy_error<=PRESSURE_TOL),source_interpolation=bool(interpolation<=CONTINUUM_REFINE_TOL))
        return dict(n=n,qualified=all(gates.values()),gates=gates,native_calls=s.eos.calls,radius=r,omega=float(omega),internal_energy=float(e),central_pressure=float(pc),surface_pressure=float(p),mass=float(mu),mass_error=float(mass_error),surface_error=float(surface_error),virial_relative=float(virial_error),entropy_error=s.max_entropy_error,source_inverse_interpolation_error=float(interpolation),pressure_midpoints=mids)
    except (RuntimeError,ValueError,FloatingPointError,OverflowError) as exc:
        return dict(n=n,qualified=False,rejection=str(exc),native_calls=s.eos.calls)


def compare_shells(a,c):
    contrast=c['central_pressure']-1
    if not contrast>0:raise ValueError('nonpositive continuous pressure contrast')
    return dict(radius=relative(a['radius'],c['radius']),omega=relative(a['omega'],c['omega']),internal_energy=relative(a['internal_energy'],c['internal_energy']),pressure=float(np.max(abs(np.array(a['pressure'])-c['pressure_midpoints'][str(a['n'])]))/contrast))


def verify(new,old,profile,driver,author_archive,author,mass,report):
    verify_versions(new,old);authenticate(author_archive,ARCHIVE_SHA256)
    for f,h in AUTHOR_PINS.items():authenticate(author/f,h)
    table={tuple(map(int,l.split()[:2])):float(l.split()[2]) for l in authenticate(mass,MASS_SHA).read_text().splitlines()[5:]}
    p=Profile(profile);row=next(r for r in p.rows if int(r['zone'])==ZONE);rho=10**float(row['logRho']);temp=float(row['temperature']);ab=equilibrium_seed(physical_abundance(row,table),temp);s=FixedEntropy(driver,rho,temp,ab)
    shells=[shell_control(driver,rho,temp,ab,n) for n in COUNTS];contin=[continuous_control(driver,rho,temp,ab,n) for n in ISENTROPE_COUNTS]
    comparisons=[];cont_refine=[];qualified=False
    if all(x['qualified'] for x in shells+contin):
        comparisons=[compare_shells(a,contin[-1]) for a in shells]
        cont_refine=[max(relative(a[k],b[k]) for k in ('radius','omega','internal_energy','central_pressure')) for a,b in zip(contin,contin[1:])]
        good_trend=all(comparisons[2][k]<comparisons[1][k]<comparisons[0][k] for k in ('radius','omega','pressure'))
        qualified=good_trend and max(comparisons[-1][k] for k in ('radius','omega','internal_energy'))<=FINE_GLOBAL_TOL and comparisons[-1]['pressure']<=FINE_PROFILE_TOL and cont_refine[-1]<=CONTINUUM_REFINE_TOL
    out=dict(scope='manufactured static pressure-confined isentropic Newtonian baryonic-mass sphere, not radiative structure or evolving stellar track',profile_sha256=PROFILE_SHA,zones_sha256=ZONES_SHA,source_driver_sha256=PROBE_SHA,source_archive_sha256=ARCHIVE_SHA256,mass_source_sha256=MASS_SHA,
        frozen=dict(zone=ZONE,rho=rho,temp=temp,mass=TOTAL_MASS,G=G,msun=MSUN,counts=COUNTS,isentropic_nodes=ISENTROPE_COUNTS,rho_log_bounds=RHO_BOUNDS,T_log_margin=T_BOUND,native_cap=NATIVE_CAP,centre_start=CENTRE_START,root_tol=ROOT_TOL,continuum_tol=CONTINUUM_TOL,press_tol=PRESSURE_TOL,gravity_tol=GRAVITY_TOL,continuum_refinement_tol=CONTINUUM_REFINE_TOL,fine_global_tol=FINE_GLOBAL_TOL,fine_profile_tol=FINE_PROFILE_TOL,Pext=s.pext,initial_entropy=s.s0,R0=s.r0,Egrav=s.egrav,uniform_pressure_contrast=.5*s.beta),shells=shells,continuous=contin,comparison=comparisons,continuum_refinement=cont_refine,qualified=bool(qualified))
    report.write_text(json.dumps(out,indent=2,sort_keys=True,allow_nan=False)+'\n')


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    for n in ('new','old','profile','driver','author_archive','author','mass','report'):a.add_argument('--'+n.replace('_','-'),dest=n,type=Path,required=True)
    verify(**vars(a.parse_args()))
