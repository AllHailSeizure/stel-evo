"""Reduced hydrostatic pp-I expansion: manufactured exact energy-ledger control."""
import argparse
import json
import math
import subprocess
from pathlib import Path
import numpy as np
from scipy.optimize import root
from numpy.polynomial.legendre import leggauss
from stel_evo.hydrogen import Abundances,A,Z,SPECIES,MASS_EXCESS,MEV_PER_MOL
from verify_mesa_finite_core import Profile,ZONES_SHA
from verify_mesa_core_profile import PROFILE_SHA,PROBE_SHA,physical_abundance,verify_versions
from verify_mesa_builder_constraints import ARCHIVE_SHA256,MASS_SHA,authenticate
from verify_mesa_composition_energy import AUTHOR_PINS
from verify_native_mixed_pp import ZONE,NATIVE_CAP,DATA,DURATION,P,D,H3,H4,RR,Q,NU,S,bare_rates,fluxes,equilibrium_seed,relative
from verify_native_hydrostatic_shells import FixedEntropy,gravity,independent_gravity,shell_control,TOTAL_MASS,PRESSURE_TOL,GRAVITY_TOL

STATIC_PROOF_SHA='5675a75ccd75855499a1435e60d966211745b8e30063d3c15e94d2b37fdb0235'
CASES=(('BE',3,4),('BE',3,8),('BE',3,16),('BE',6,8),('BE',12,8),('EM',3,8),('EM',3,16))
TIME_TOL=1e-4
SPACE_TOL=1e-3
ENERGY_TOL=1e-6
LEDGER_TOL=1e-12
WORK_TOL=1e-7
QCOUNTS=(8,16)
ROOT_TOL=2e-9
ROOT_CAP=1000
Y_FLOOR=1e-12
D_FLOOR=1e-30
CHANGE_FLOOR=1e-10
GRAV_CHANGE_FLOOR=1e-12


def exact_d_update(old,production,lam,dt,method):
    if min(old,production,lam,dt)<=0 or not np.isfinite([old,production,lam,dt]).all():raise ValueError('invalid positive reduced D parameters')
    if method=='BE':return (old+dt*production)/(1+dt*lam)
    if method=='EM':return old*math.exp(-lam*dt)+(production/lam)*(-math.expm1(-lam*dt))
    raise ValueError('unknown D method')


def work(v0,v1,pressure,vol_scale,grav_scale,count,independent=False):
    """Exact declared linear-volume path, integrated per-shell work in erg."""
    v0=np.asarray(v0);v1=np.asarray(v1);dv=v1-v0;xs,ws=leggauss(count);g=np.zeros_like(dv)
    calc=independent_gravity if independent else gravity
    for x,w in zip(xs,ws):g+=.5*w*calc(v0+.5*(x+1)*dv)[1]
    return dv*(pressure*vol_scale+grav_scale*g)


def composition(ab,pp,hh,yd):
    y=ab.Y.copy();pd=pp+y[D]-yd;ext=np.array([pp,pd,hh]);new=y+S@ext;new[D]=yd
    if min(ext)<0 or min(new[P],new[D],new[H3],new[H4])<=0:raise ValueError('nonpositive reduced accepted composition or extent')
    x=np.asarray(ab.X,dtype=float).copy();x[[P,D,H3,H4]]=A[[P,D,H3,H4]]*new[[P,D,H3,H4]]
    return Abundances(tuple(x),ab.spectators),ext


def phase(a,b):
    x=.5*(np.asarray(a.X)+np.asarray(b.X))
    if a.spectators!=b.spectators:raise ValueError('changed spectator inventory')
    return Abundances(tuple(x),a.spectators)


def scaled_error(a,b,floor):return abs(a-b)/max(abs(a),abs(b),floor)


def relative_vector(a,b,floor):
    return max(scaled_error(float(x),float(y),floor) for x,y in zip(a,b))


def solve_hybr(residual,guess):
    return root(residual,guess,method="hybr",options=dict(xtol=ROOT_TOL,eps=1e-10,maxfev=ROOT_CAP))


class HydroHeat:
    def __init__(self,driver,rho,temp,ab,n,method,steps,static,nonlinear_solver=solve_hybr):
        self.nonlinear_solver=nonlinear_solver;self.s=FixedEntropy(driver,rho,temp,ab);self.n=n;self.method=method;self.steps=steps;self.dt=DURATION/steps;self.ab0=ab
        self.static_calls=static['native_calls'];self.s.eos.cap=NATIVE_CAP-self.static_calls
        self.rho0=np.array(static['density_fraction'])*rho;self.temp0=np.array(static['temperature_fraction'])*temp
        self.z=np.log(self.rho0/rho);self.t=np.log(self.temp0/temp);self.ab=[ab]*n;self.points=[self.point(self.z[i],self.t[i],ab) for i in range(n)]
        self.v0=np.exp(-self.z)/n;self.omega0=gravity(self.v0)[0];self.e0=np.array([p['energy'] for p in self.points]);self.p0=np.array([p['pressure'] for p in self.points]);self.cell_mass=TOTAL_MASS/n
        self.pcheck(self.z,self.points);self.total_ext=np.zeros((n,3));self.total_work=np.zeros(n);self.maxima={};self.max_root_calls=0;self.path=[];self.failure=None
    def point(self,z,t,ab):
        # Use same local bracket as static, plus original physical and atomic source guards.
        from verify_native_hydrostatic_shells import RHO_BOUNDS,T_BOUND
        if not RHO_BOUNDS[0]<=z<=RHO_BOUNDS[1] or not -T_BOUND<=t<=T_BOUND:raise ValueError('heating left frozen local source bracket')
        return self.s.eos.point(self.s.rho*math.exp(z),self.s.temp*math.exp(t),ab)
    def pcheck(self,z,pts):
        v=np.exp(-z)/self.n;omega,g=gravity(v);oi,gi=independent_gravity(v);p=np.array([a['pressure']/self.s.pext for a in pts]);r=max(abs(p-1-self.s.beta*gi));virial=abs(3*float((p-1)@v)+self.s.beta*oi)/abs(self.s.beta*oi)
        mass=max(abs(v*np.exp(z)*self.n-1));err=max(relative(omega,oi),max(relative(a,b) for a,b in zip(g,gi)))
        if max(r,virial,mass)>PRESSURE_TOL or err>GRAVITY_TOL:raise ValueError('accepted independent pressure, mass, gravity or virial gate failed')
        return dict(pressure=float(r),virial=float(virial),mass=float(mass),gravity=float(err))
    def accumulate(self,metrics):
        for k,v in metrics.items():self.maxima[k]=max(self.maxima.get(k,0.),float(v))
    def step(self):
        z0=self.z.copy();t0=self.t.copy();ab0=list(self.ab);p0=self.points;v0=np.exp(-z0)/self.n;u0=np.array([p['energy'] for p in p0]);dt=self.dt
        f0=np.array([fluxes(self.s.rho*math.exp(z),bare_rates(self.s.temp*math.exp(t)),a.Y) for z,t,a in zip(z0,t0,ab0)])
        pp0=f0[:,0]*dt;hh0=f0[:,2]*dt;scaleE=np.maximum(abs(f0@(Q-NU))*dt,abs(u0)*1e-8);therm=scaleE/u0
        def state(x):
            xx=np.asarray(x).reshape(self.n,5);z=z0+xx[:,0]*therm;t=t0+xx[:,1]*therm;pp=pp0*np.exp(xx[:,2]);hh=hh0*np.exp(xx[:,3]);d=np.array([a.Y[D] for a in ab0])*np.exp(xx[:,4]);pairs=[composition(a,p,h,yd) for a,p,h,yd in zip(ab0,pp,hh,d)];ab=[a for a,e in pairs];ext=np.array([e for a,e in pairs]);pts=[self.point(float(zi),float(ti),a) for zi,ti,a in zip(z,t,ab)];v=np.exp(-z)/self.n;om,g=gravity(v)
            return z,t,ab,ext,pts,v,om,g
        def kinetic(z,t,ab,ext):
            if self.method=='BE':zz=z;tt=t;aa=ab
            else:zz=.5*(z0+z);tt=.5*(t0+t);aa=[phase(a,b) for a,b in zip(ab0,ab)]
            rr=self.s.rho*np.exp(zz);fr=np.array([bare_rates(self.s.temp*math.exp(float(ti))) for ti in tt]);ys=np.array([a.Y for a in aa]);f=np.array([fluxes(float(r),k,y) for r,k,y in zip(rr,fr,ys)]);lam=rr*fr[:,1]*ys[:,P];d=np.array([exact_d_update(a.Y[D],fi[0],l,dt,self.method) for a,fi,l in zip(ab0,f,lam)])
            return f,d,lam
        def residual(x):
            z,t,ab,ext,pts,v,om,g=state(x);f,d,lam=kinetic(z,t,ab,ext);w=work(v0,v,self.s.pext,self.s.v0,self.s.egrav,QCOUNTS[0])/self.cell_mass;heat=ext@(Q-NU);u=np.array([p['energy'] for p in pts]);p=np.array([p['pressure'] for p in pts]);res=np.column_stack(((p/self.s.pext-1-self.s.beta*g)/therm,(u-u0+w-heat)/scaleE,(ext[:,0]-dt*f[:,0])/pp0,(ext[:,2]-dt*f[:,2])/hh0,np.log(np.array([a.Y[D] for a in ab])/d)))
            return res.ravel()
        # Independent initial thermal/no-expansion guess, no previous solution
        # or source-reference trajectory used to adjust acceptance.
        guess=np.zeros((self.n,5));guess[:,1]=.5
        sol=self.nonlinear_solver(residual,guess.ravel());self.max_root_calls=max(self.max_root_calls,sol.nfev)
        if not sol.success or np.max(abs(residual(sol.x)))>ENERGY_TOL:
            # Observational-only diagnostic. Use the residual already returned
            # by HYBR; do not evaluate/native-fetch/SOLVE the rejected state.
            x=np.asarray(sol.x).reshape(self.n,5);raw=np.asarray(sol.fun).reshape(self.n,5)
            z=z0+x[:,0]*therm;t=t0+x[:,1]*therm;physical=raw.copy();physical[:,0]*=therm*self.s.pext;physical[:,1]*=scaleE;physical[:,2]*=pp0;physical[:,3]*=hh0
            from verify_native_hydrostatic_shells import RHO_BOUNDS,T_BOUND
            from verify_native_mixed_pp import hot_domain
            from stel_evo.freeeos_mapping import FrozenFreeEosMixture
            supported=True;cache_hits=[];state_error=None
            try:
                for i in range(self.n):
                    if not RHO_BOUNDS[0]<=z[i]<=RHO_BOUNDS[1] or not -T_BOUND<=t[i]<=T_BOUND:raise ValueError('outside frozen local bracket')
                    a,_=composition(ab0[i],pp0[i]*math.exp(x[i,2]),hh0[i]*math.exp(x[i,3]),ab0[i].Y[D]*math.exp(x[i,4]));rr=self.s.rho*math.exp(z[i]);tt=self.s.temp*math.exp(t[i]);hot_domain(rr,tt);hot_domain(FrozenFreeEosMixture(a).density_to_atomic_reference(rr),tt);cache_hits.append((float(rr),float(tt),a.X,a.spectators) in self.s.eos.cache)
            except (ValueError,OverflowError,FloatingPointError) as exc:supported=False;state_error=str(exc)
            tri=np.zeros((self.n*5,self.n*5));tri[np.triu_indices(self.n*5)]=sol.r;sv=np.linalg.svd(tri,compute_uv=False);condition=float(sv[0]/sv[-1]) if sv[-1]>0 else None
            self.failure=dict(step=len(self.path)+1,solver_success=bool(sol.success),solver_status=int(sol.status),nfev=int(sol.nfev),scaled_residual=raw.tolist(),scaled_max=float(np.max(abs(raw))),unscaled_residual=physical.tolist(),unscaled_columns=['pressure dyn/cm2','thermal erg/g','pp extent mol/g','He3He3 extent mol/g','log D ratio'],solver_unknowns=x.tolist(),trial_log_density=z.tolist(),trial_log_temperature=t.tolist(),source_bounds_supported=supported,source_state_error=state_error,exact_cache_presence=cache_hits,approximate_jacobian_condition=condition,approximate_jacobian_singular_values=sv.tolist(),native_calls_at_failure=self.s.eos.calls+self.static_calls)
            raise ValueError('frozen reduced heating nonlinear root failed: '+str(sol.message))
        z,t,ab,ext,pts,v,om,g=state(sol.x);f,d,lam=kinetic(z,t,ab,ext);w=work(v0,v,self.s.pext,self.s.v0,self.s.egrav,QCOUNTS[0])/self.cell_mass;wi=work(v0,v,self.s.pext,self.s.v0,self.s.egrav,QCOUNTS[1],independent=True)/self.cell_mass
        heat=ext@(Q-NU);gross=ext@Q;nu=ext@NU;u=np.array([p['energy'] for p in pts]);du=u-u0;previous=gravity(v0)[0];exactwork=(self.s.pext*self.s.v0*float(np.sum(v-v0))+self.s.egrav*(om-previous))/self.cell_mass
        # Independently reconstruct integrated pD at frozen BE or EM source
        # coefficients. EM integral uses analytic D(t), not the extent identity.
        oldd=np.array([a.Y[D] for a in ab0]);newd=np.array([a.Y[D] for a in ab]);expected_pd=dt*lam*newd if self.method=='BE' else dt*f[:,0]+(oldd-f[:,0]/lam)*(-np.expm1(-lam*dt))
        ferrors=[relative_vector(ext[:,0],dt*f[:,0],1e-30),relative_vector(ext[:,1],expected_pd,1e-30),relative_vector(ext[:,2],dt*f[:,2],1e-30),relative_vector(newd,d,D_FLOOR)]
        rest=[];baryon=[];charge=[];stoich=[]
        for a,b,e in zip(ab0,ab,ext):
            delta=b.Y-a.Y;rest.append(relative(float(MASS_EXCESS@(-delta)*MEV_PER_MOL),float(e@Q)));baryon.append(abs(float(A@b.Y)+b.spectator_baryon_fraction-1));charge.append(abs(b.electron_fraction-a.electron_fraction+e[0]));stoich.append(float(np.max(abs(delta-S@e))))
            if a.spectators!=b.spectators or any(a.X[j]!=b.X[j] for j in range(len(A)) if j not in (P,D,H3,H4)):raise ValueError('fixed isotope inventory changed')
        energy=max(abs(du+wi-heat)/np.maximum(abs(heat),abs(u0)*CHANGE_FLOOR));global_error=abs(float(np.sum(du)+exactwork-np.sum(heat)))/max(abs(float(np.sum(heat))),float(np.sum(abs(u0)))*CHANGE_FLOOR)
        work_error=max(abs(w-wi)/np.maximum(abs(wi),abs(heat)*CHANGE_FLOOR));gravity_work_error=abs(float(np.sum(wi))-exactwork)/max(abs(exactwork),abs(float(np.sum(heat)))*CHANGE_FLOOR)
        if max(energy,global_error,max(rest),max(ferrors))>ENERGY_TOL or max(baryon+charge+stoich)>LEDGER_TOL or max(work_error,gravity_work_error)>WORK_TOL:raise ValueError('independent reduced heating energy/extent/gravity-work ledger failed')
        self.accumulate(dict(**self.pcheck(z,pts),energy=energy,global_step_energy=global_error,rest=max(rest),baryon=max(baryon),charge=max(charge),stoich=max(stoich),reaction_and_D=max(ferrors),work=work_error,gravity_work=gravity_work_error,source_root=float(np.max(abs(residual(sol.x))))))
        self.z=z;self.t=t;self.ab=ab;self.points=pts;self.total_ext+=ext;self.total_work+=wi;self.path.append(dict(z=z.tolist(),t=t.tolist(),extents=self.total_ext.tolist()))
    def endpoint(self):
        from stel_evo.hydrogen import coefficients
        from stel_evo.freeeos_mapping import FrozenFreeEosMixture
        from verify_native_mixed_pp import neutral_h2_offset,hot_domain
        from verify_mesa_composition_energy import native_states
        v=np.exp(-self.z)/self.n;om,g=gravity(v);u=np.array([p['energy'] for p in self.points]);du=u-self.e0;heat=self.total_ext@(Q-NU);gross=self.total_ext@Q;nu=self.total_ext@NU;dY=np.array([a.Y-self.ab0.Y for a in self.ab]);pv=self.s.pext*self.s.v0*float(np.sum(v-self.v0));dg=self.s.egrav*(om-self.omega0);total_heat=float(np.sum(heat))*self.cell_mass
        final_energy_error=abs(float(np.sum(du))*self.cell_mass+pv+dg-total_heat)/abs(total_heat)
        work_error=abs(float(np.sum(self.total_work))*self.cell_mass-pv-dg)/max(abs(pv+dg),abs(total_heat)*CHANGE_FLOOR)
        final_gross=float(np.sum(gross));final_rest=float(np.sum(dY@(-MASS_EXCESS))*MEV_PER_MOL)
        mass_release=relative(final_gross,final_rest)
        req={};native_error=[];rate_error=[]
        for i,(z,t,a,p) in enumerate(zip(self.z,self.t,self.ab,self.points)):
            mix=FrozenFreeEosMixture(a);r=mix.density_to_atomic_reference(self.s.rho*math.exp(z));temp=self.s.temp*math.exp(t);hot_domain(r,temp);req[str(i)]=(r,temp,mix.eps)
            rate_error.append(relative_vector(bare_rates(temp),coefficients(temp)[list(RR)],1e-300))
        if self.s.eos.calls+len(req)>self.s.eos.cap:raise ValueError('frozen native cap includes endpoint audit')
        self.s.eos.calls+=len(req);states,identity=native_states(self.s.eos.driver,req)
        for i,(a,p) in enumerate(zip(self.ab,self.points)):
            raw=states[str(i)];mix=FrozenFreeEosMixture(a);energy=mix.specific_to_baryonic(raw['energy'])-neutral_h2_offset(a);native_error.extend([relative(energy,p['energy']),relative(raw['pressure'],p['pressure']),relative(mix.specific_to_baryonic(raw['cv']),p['cv'])])
        if max(final_energy_error,mass_release)>ENERGY_TOL or work_error>WORK_TOL or max(native_error+rate_error)>1e-12:raise ValueError('independent endpoint or global cumulative ledger failed')
        volume_change=float(np.sum(v-self.v0));radius_change=float(np.sum(v)**(1/3)-np.sum(self.v0)**(1/3));temperature_change=float(np.mean(self.s.temp*np.exp(self.t)-self.temp0));density_change=float(np.mean(self.s.rho*np.exp(self.z)-self.rho0))
        if min(volume_change,radius_change,temperature_change)<=0:raise ValueError('reduced manufactured object did not expand and heat')
        stats=dict(heat=total_heat,gross=final_gross*self.cell_mass,candidate_nu=float(np.sum(nu))*self.cell_mass,internal_energy_change=float(np.sum(du))*self.cell_mass,gravity_energy_change=dg,external_work=pv,volume_change=volume_change,radius_change=radius_change,mean_temperature_change=temperature_change,mean_density_change=density_change,mean_species_change=dY.mean(axis=0).tolist(),mean_final_D=float(np.mean([a.Y[D] for a in self.ab])),mean_extents=self.total_ext.mean(axis=0).tolist())
        return dict(qualified=True,method=self.method,n=self.n,steps=self.steps,native_calls=self.static_calls+self.s.eos.calls,static_calls=self.static_calls,max_root_calls=self.max_root_calls,metrics=self.maxima,global_energy_error=final_energy_error,global_work_error=work_error,global_rest_relative=mass_release,endpoint_native_relative=max(native_error),endpoint_native_identity=identity,endpoint_rate_relative=max(rate_error),stats=stats,path=self.path,scales=dict(total_initial_energy=float(np.sum(self.e0))*self.cell_mass,gravity_scale=self.s.egrav,temperature=self.s.temp,density=self.s.rho))


def run(driver,rho,temp,ab,method,n,steps,nonlinear_solver=solve_hybr):
    static=shell_control(driver,rho,temp,ab,n)
    if not static['qualified']:return dict(method=method,n=n,steps=steps,qualified=False,rejection='static seed failed',static=static)
    model=None
    try:
        model=HydroHeat(driver,rho,temp,ab,n,method,steps,static,nonlinear_solver)
        for _ in range(steps):model.step()
        return model.endpoint()
    except (RuntimeError,ValueError,FloatingPointError,OverflowError,subprocess.TimeoutExpired) as exc:
        return dict(method=method,n=n,steps=steps,qualified=False,rejection=str(exc),native_calls=static['native_calls']+(model.s.eos.calls if model else 0),completed_steps=len(model.path) if model else 0,accepted_metrics=model.maxima if model else {},path=model.path if model else [],root_failure_diagnostic=model.failure if model else None)


def compare(a,b):
    x,y=a['stats'],b['stats'];s=a['scales'];t=b['scales'];floors={k:max(s['total_initial_energy'],t['total_initial_energy'])*CHANGE_FLOOR for k in ('heat','gross','candidate_nu','internal_energy_change','external_work')};floors['gravity_energy_change']=max(s['gravity_scale'],t['gravity_scale'])*GRAV_CHANGE_FLOOR;floors.update(volume_change=GRAV_CHANGE_FLOOR,radius_change=CHANGE_FLOOR,mean_temperature_change=s['temperature']*CHANGE_FLOOR,mean_density_change=s['density']*CHANGE_FLOOR,mean_final_D=D_FLOOR)
    errors={k:scaled_error(x[k],y[k],v) for k,v in floors.items()}
    errors['species_change']=max(scaled_error(v,w,D_FLOOR if j==D else Y_FLOOR) for j,(v,w) in enumerate(zip(x['mean_species_change'],y['mean_species_change'])))
    errors['extents']=relative_vector(x['mean_extents'],y['mean_extents'],Y_FLOOR)
    return errors


def verify(new,old,profile,driver,author_archive,author,mass,static_proof,report):
    verify_versions(new,old);authenticate(author_archive,ARCHIVE_SHA256)
    for f,h in AUTHOR_PINS.items():authenticate(author/f,h)
    table={tuple(map(int,l.split()[:2])):float(l.split()[2]) for l in authenticate(mass,MASS_SHA).read_text().splitlines()[5:]}
    static=json.loads(authenticate(static_proof,STATIC_PROOF_SHA).read_text())
    if not static['qualified']:raise ValueError('exact static qualification proof failed')
    p=Profile(profile);row=next(r for r in p.rows if int(r['zone'])==ZONE);rho=10**float(row['logRho']);temp=float(row['temperature']);ab=equilibrium_seed(physical_abundance(row,table),temp)
    rs=[run(driver,rho,temp,ab,*c) for c in CASES];d={};qualified=False
    if all(r['qualified'] for r in rs):
        d=dict(be_coarse=compare(rs[0],rs[1]),be_fine=compare(rs[1],rs[2]),em_fine=compare(rs[5],rs[6]),method_fine=compare(rs[2],rs[6]),space_coarse=compare(rs[1],rs[3]),space_fine=compare(rs[3],rs[4]))
        space_keys=('heat','internal_energy_change','gravity_energy_change','external_work','radius_change','mean_temperature_change')
        time=max(max(d[k].values()) for k in ('be_fine','em_fine','method_fine'))<=TIME_TOL and all(d['be_fine'][k]<d['be_coarse'][k] for k in space_keys)
        space=all(d['space_fine'][k]<d['space_coarse'][k] for k in space_keys) and max(d['space_fine'][k] for k in space_keys)<=SPACE_TOL
        qualified=time and space
    out=dict(scope='manufactured quasistatic isolated pressure-confined self-gravitating reduced pp-I, no radiative transport/convection/mixing/full network/weak/screening/stellar track',static_proof_sha256=STATIC_PROOF_SHA,profile_sha256=PROFILE_SHA,zones_sha256=ZONES_SHA,source_driver_sha256=PROBE_SHA,source_archive_sha256=ARCHIVE_SHA256,mass_source_sha256=MASS_SHA,rate_source_sha256=DATA['rate_sha256'],
        frozen=dict(cases=CASES,duration=DURATION,mass=TOTAL_MASS,native_cap=NATIVE_CAP,root_tol=ROOT_TOL,root_cap=ROOT_CAP,time_tol=TIME_TOL,space_tol=SPACE_TOL,energy_tol=ENERGY_TOL,ledger_tol=LEDGER_TOL,work_tol=WORK_TOL,quadratures=QCOUNTS,Y_floor=Y_FLOOR,D_floor=D_FLOOR,energy_temperature_density_radius_change_floor=CHANGE_FLOOR,gravity_volume_change_floor=GRAV_CHANGE_FLOOR),results=rs,comparisons=d,qualified=bool(qualified))
    report.write_text(json.dumps(out,indent=2,sort_keys=True,allow_nan=False)+'\n')


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    for n in ('new','old','profile','driver','author_archive','author','mass','static_proof','report'):a.add_argument('--'+n.replace('_','-'),dest=n,type=Path,required=True)
    verify(**vars(a.parse_args()))
