"""Experimental quasi-static hydrogen evolution of a finite hot mass model.

The underlying candidate fully ionized EOS, rate, screening and boundary assumptions
are not a verified full-star main-sequence model. Unsupported layers halt.
"""
from dataclasses import dataclass, fields
import math
import hashlib
import json
import re

import numpy as np
from scipy.integrate import simpson
from scipy.interpolate import PchipInterpolator, PPoly

from .hydrogen import Abundances, SpectatorIsotope, A, SPECIES, BurningError, burn, evaluate, mix_shells, _DATA, _capture_source
from .mass_structure import MassBoundary, MassProfile, MassState, solve_mass_structure
from .microphysics import G_CGS, positive
from .stellar_eos import specific_internal_energy
from .structure import Scales, StructureError


@dataclass(frozen=True)
class EnergyLedger:
    nuclear_erg: float
    neutrino_erg: float
    emitted_erg: float
    thermal_change_erg: float
    gravity_change_erg: float
    boundary_work_erg: float
    unexplained_erg: float
    relative_residual: float


@dataclass(frozen=True)
class EvolutionState:
    age_s: float
    mass_edges_g: np.ndarray
    shell_mass_fractions: np.ndarray
    profile: MassProfile
    screening: str
    energy: EnergyLedger | None = None
    iterations: int = 0
    shell_pp_heat_erg_g_s: np.ndarray | None = None
    shell_cno_heat_erg_g_s: np.ndarray | None = None
    shell_neutrino_erg_g_s: np.ndarray | None = None
    be7_capture_sha256: str | None = None
    uniform_spectators: tuple[SpectatorIsotope,...] = ()

    def __post_init__(self):
        e=np.array(self.mass_edges_g,dtype=float,copy=True)
        x=np.array(self.shell_mass_fractions,dtype=float,copy=True)
        if (e.ndim!=1 or len(e)<3 or x.shape!=(len(e)-1,len(A)) or e[0]!=0
            or not np.all(np.isfinite(e)) or np.any(np.diff(e)<=0)
            or not np.allclose(np.diff(e),e[-1]/len(x),rtol=1e-12,atol=0)
            or self.profile.mass_total_g != e[-1] or not math.isfinite(self.age_s)
            or self.age_s<0):
            raise ValueError("invalid state; uniform baryonic mass shells required")
        if self.be7_capture_sha256 is not None and (
                not isinstance(self.be7_capture_sha256,str)
                or re.fullmatch(r"[0-9a-f]{64}",self.be7_capture_sha256) is None):
            raise ValueError("invalid Be7 capture source digest")
        if self.screening not in ("none","weak_debye"):
            raise ValueError("invalid checkpoint screening")
        if self.profile.eos=="research_fermi_gas" and (self.screening!="none" or self.be7_capture_sha256 is not None):
            raise ValueError("research Fermi evolution requires bare rates, no Be7 replacement")
        spectators=tuple(self.uniform_spectators)
        for r in x:
            Abundances(tuple(r),spectators)
        object.__setattr__(self,"uniform_spectators",spectators)
        for n in ("shell_pp_heat_erg_g_s","shell_cno_heat_erg_g_s","shell_neutrino_erg_g_s"):
            if getattr(self,n) is not None:
                ar=np.array(getattr(self,n),dtype=float,copy=True)
                if ar.shape!=(len(x),) or not np.all(np.isfinite(ar)):
                    raise ValueError("invalid shell energy diagnostics")
                ar.setflags(write=False)
                object.__setattr__(self,n,ar)
        e.setflags(write=False); x.setflags(write=False)
        object.__setattr__(self,"mass_edges_g",e)
        object.__setattr__(self,"shell_mass_fractions",x)

    @property
    def central_hydrogen(self):
        # Constant extrapolation of first shell center to the true center.
        return float(self.shell_mass_fractions[0,SPECIES.index("p")])


def _centers(edges):
    return (edges[1:]+edges[:-1])/2


def _composition(edges,x,uniform_spectators=()):
    m=_centers(edges)
    # Uniform mass shells: linear interpolation between uniform centers with
    # constant endpoint extension has exact global inventory integral.
    def comp(mass):
        return Abundances(tuple(np.interp(mass,m,col) for col in x.T),uniform_spectators)
    return comp


def _profile_interpolator(profile,name):
    a=(profile.mass_g/profile.mass_total_g)**(1/3)
    return PchipInterpolator(a,getattr(profile,name),extrapolate=False)

def _sample(profile,m,name):
    return _profile_interpolator(profile,name)((np.asarray(m)/profile.mass_total_g)**(1/3))


def _convective_shells(profile,m):
    """Reject an abundance mesh that would connect across a resolved barrier.

    The existing Schwarzschild criterion uses two PCHIP interpolants in
    cubic-root mass. Check their difference at knots and interior extrema,
    not just at shell centers. This qualifies the represented profile,
    not stable layers unresolved by the structure solver itself.
    """
    rad=_profile_interpolator(profile,"nabla_rad")
    ad=_profile_interpolator(profile,"nabla_ad")
    delta=PPoly(rad.c-ad.c,rad.x,extrapolate=False)
    centers=(np.asarray(m)/profile.mass_total_g)**(1/3)
    conv=delta(centers)>0
    if np.any(conv[:-1] & conv[1:]):
        extrema=delta.derivative().roots(extrapolate=False)
        probes=np.concatenate((delta.x,extrema[np.isfinite(extrema)]))
        stable=probes[delta(probes)<=0]
        # A stable probe strictly between two convective centers cannot
        # be represented by the contiguous-center mixing prescription.
        right=np.searchsorted(centers,stable,side="right")
        right=right[(right>0) & (right<len(centers))]
        if np.any(conv[right-1] & conv[right]):
            raise BurningError("composition mesh under-resolves a radiative barrier; refine mass shells")
    return conv


def _check_domain(p):
    if (np.any(p.temperature_k<5e6) or np.any(p.temperature_k>4e7)
        or np.any(p.density_cgs<1.) or np.any(p.density_cgs>200.)):
        raise BurningError("profile outside candidate burning domain; cooler layers not validated")
    # The opt-in research Fermi EOS is nonrelativistic and fully ionized;
    # neither it nor the analytic EOS models certify physical source coverage.
    if p.surface_luminosity<=0:
        raise BurningError("positive surface luminosity required")


def initialize(boundary,scales,abundances,opacity,*,shells=16,screening,
               initial_profile=None,tolerance=1e-7,points=1001,eos="ideal_gas",be7_capture=None,
               research_uniform_spectators=False):
    """Find equilibrium; explicitly opt in to a uniform fixed spectator research reservoir."""
    if not isinstance(abundances,Abundances) or not isinstance(shells,int) or isinstance(shells,bool) or shells<2:
        raise ValueError("initial isotope mix and >=2 shells required")
    if type(research_uniform_spectators) is not bool:
        raise ValueError("research_uniform_spectators must be bool")
    if abundances.spectators and not research_uniform_spectators:
        raise ValueError("spectator evolution requires explicit research_uniform_spectators=True")
    capture_sha=_capture_source(be7_capture)
    if eos=="research_fermi_gas" and (screening!="none" or capture_sha is not None):
        raise ValueError("research Fermi evolution requires bare rates, no Be7 replacement")
    edges=np.linspace(0,boundary.mass_g,shells+1)
    edges[-1]=boundary.mass_g
    x=np.tile(abundances.X,(shells,1))
    p=solve_mass_structure(boundary,scales,abundances,opacity,
                           lambda s:evaluate(s.density_cgs,s.temperature_k,s.composition,
                                             screening=screening,be7_capture=be7_capture).heat_erg_g_s,
                           initial=initial_profile,tolerance=tolerance,points=points,eos=eos)
    _check_domain(p)
    local=[evaluate(float(d),float(t),abundances,screening=screening,be7_capture=be7_capture)
           for d,t in zip(_sample(p,_centers(edges),"density_cgs"),_sample(p,_centers(edges),"temperature_k"))]
    return EvolutionState(0.,edges,x,p,screening,None,0,
                          np.array([v.pp_heat_erg_g_s for v in local]),
                          np.array([v.cno_heat_erg_g_s for v in local]),
                          np.array([v.reaction_neutrino_erg_g_s for v in local]),capture_sha,abundances.spectators)


def _integral_on_mass(x, values, M):
    return float(simpson(values*(3*M*x*x),x=x))


def _global_ledger(old,new,dt,gross,nu):
    # Interpolate both hydrostatic solutions on a fine common mass-coordinate
    # grid, independently from the shell-integrated nuclear network.
    M=old.mass_total_g
    x=np.linspace(0,1,max(2001,2*len(old.mass_g),2*len(new.mass_g)))
    m=M*x**3
    if old.eos!=new.eos:
        raise ValueError("EOS changed across evolution step")
    def u(p):
        return specific_internal_energy(_sample(p,m,"pressure_cgs"),_sample(p,m,"temperature_k"),
                                        _sample(p,m,"density_cgs"),p.eos)
    u_old,u_new=u(old),u(new)
    r_old=_sample(old,m,"radius_cm");r_new=_sample(new,m,"radius_cm")
    omega=np.zeros_like(x)
    omega[1:]=G_CGS*m[1:]*(1/r_old[1:]-1/r_new[1:])
    du=_integral_on_mass(x,u_new-u_old,M)
    dg=_integral_on_mass(x,omega,M)
    dv=4*math.pi/3*(new.radius_surface_cm-old.radius_surface_cm)*(
        new.radius_surface_cm**2+new.radius_surface_cm*old.radius_surface_cm+old.radius_surface_cm**2)
    pwork=.5*(old.surface_pressure_cgs+new.surface_pressure_cgs)*dv
    # The structure BVP carries time-averaged net source for this implicit step.
    emitted=new.surface_luminosity*dt
    err=gross-nu-emitted-du-dg-pwork
    return EnergyLedger(gross,nu,emitted,du,dg,pwork,err,abs(err)/max(abs(gross),1e-12))


def _quasistatic_minimum(profile, mass_g):
    return 100*math.sqrt(profile.radius_surface_cm**3/(G_CGS*mass_g))


def advance(state: EvolutionState,boundary: MassBoundary,scales: Scales,opacity,
            duration_s,*,screening,tolerance=1e-7,points=1001,
            max_iterations=12,iteration_tolerance=1e-6,be7_capture=None):
    """Iterate a time-centered burn and coupled structure, reject on failure.

    Abundance and structure step limits are explicit. This API accepts one
    proposed step only, so caller may retry a smaller dt from the same state.
    No state is mutated on failure. Full stellar tracks remain unverified.
    """
    dt=positive(duration_s,"duration")
    if not isinstance(state,EvolutionState) or state.profile.mass_total_g!=boundary.mass_g:
        raise ValueError("state and boundary mass mismatch")
    if _capture_source(be7_capture)!=state.be7_capture_sha256:
        raise ValueError("Be7 capture source cannot change or be omitted across an evolution step")
    if screening!=state.screening:
        raise ValueError("screening cannot change across an evolution step")
    if state.profile.tau!=boundary.tau or (boundary.temperature_k is not None and
            abs(state.profile.temperature_k[-1]/boundary.temperature_k-1)>1e-5):
        raise ValueError("matching temperature/tau changed")
    if state.profile.surface_pressure_cgs!=boundary.pressure_cgs:
        raise ValueError("changing outer pressure unsupported")
    if not math.isfinite(state.age_s+dt) or state.age_s+dt<=state.age_s:
        raise ValueError("time step not representable")
    if not isinstance(max_iterations,int) or not 2<=max_iterations<=100:
        raise ValueError("max_iterations must be 2..100")
    if not 1e-9<=iteration_tolerance<=1e-3:
        raise ValueError("coupling tolerance outside supported range")
    old=state.profile
    _check_domain(old)
    edges=state.mass_edges_g; m=_centers(edges); dm=np.diff(edges)
    old_temperature=_sample(old,m,"temperature_k")
    old_density=_sample(old,m,"density_cgs")
    old_p_interp=_profile_interpolator(old,"pressure_cgs")
    old_rho_interp=_profile_interpolator(old,"density_cgs")
    old_t_interp=_profile_interpolator(old,"temperature_k")
    # Require hydrostatic evolution slow compared to global dynamical time.
    if dt<_quasistatic_minimum(old,boundary.mass_g):
        raise BurningError("not quasi-static on specified timestep")
    trial=old
    trial_x=state.shell_mass_fractions
    for it in range(1,max_iterations+1):
        # Time-centered composition integration; old accepted state unchanged.
        t=.5*(old_temperature+_sample(trial,m,"temperature_k"))
        d=.5*(old_density+_sample(trial,m,"density_cgs"))
        conv=_convective_shells(trial,m)
        source_x=mix_shells(edges,state.shell_mass_fractions,conv,uniform_spectators=state.uniform_spectators)
        steps=[burn(float(di),float(ti),Abundances(tuple(x),state.uniform_spectators),dt,screening=screening,be7_capture=be7_capture)
               for di,ti,x in zip(d,t,source_x)]
        if any(s.abundances.spectators!=state.uniform_spectators for s in steps):
            raise BurningError("local burn altered the fixed spectator inventory")
        new_x=mix_shells(edges,np.array([s.abundances.X for s in steps]),conv,
                         uniform_spectators=state.uniform_spectators)
        q=np.array([s.heat_erg_g/dt for s in steps])
        if np.max(abs(new_x-state.shell_mass_fractions))>.01:
            raise BurningError("composition change >0.01 per step; retry smaller dt")
        comp=_composition(edges,new_x,state.uniform_spectators)
        def net(s):
            x=(s.mass_g/old.mass_total_g)**(1/3)
            P0=float(old_p_interp(x))
            d0=float(old_rho_interp(x))
            u0=specific_internal_energy(P0,float(old_t_interp(x)),d0,old.eos)
            u=s.specific_internal_energy
            work=.5*(s.pressure_cgs+P0)*(1/s.density_cgs-1/d0)
            # Reaction neutrinos are already subtracted from q.
            return float(np.interp(s.mass_g,m,q))-(u-u0+work)/dt
        updated=solve_mass_structure(boundary,scales,comp,opacity,net,
                                     initial=trial,tolerance=tolerance,points=points,eos=old.eos)
        _check_domain(updated)
        radius_change=abs(updated.radius_surface_cm/old.radius_surface_cm-1)
        thermal_change=max(np.max(abs(_sample(updated,m,"temperature_k")/old_temperature-1)),
                           np.max(abs(_sample(updated,m,"density_cgs")/old_density-1)))
        if max(radius_change,thermal_change)>.02:
            raise BurningError("structure change >2% per step; retry smaller dt")
        delta=max(np.max(abs(_sample(updated,m,"temperature_k")/_sample(trial,m,"temperature_k")-1)),
                  np.max(abs(_sample(updated,m,"density_cgs")/_sample(trial,m,"density_cgs")-1)),
                  abs(updated.radius_surface_cm/trial.radius_surface_cm-1),
                  np.max(abs(new_x-trial_x)))
        newconv=_convective_shells(updated,m)
        if delta<=iteration_tolerance and np.array_equal(conv,newconv):
            gross=float(dm @ np.array([s.gross_erg_g for s in steps]))
            nu=float(dm @ np.array([s.reaction_neutrino_erg_g for s in steps]))
            ledger=_global_ledger(old,updated,dt,gross,nu)
            if ledger.relative_residual>.01:
                raise BurningError(f"global first-law residual {ledger.relative_residual:.6g} > 1%; reject")
            return EvolutionState(state.age_s+dt,edges,new_x,updated,screening,ledger,it,
                                  np.array([s.pp_heat_erg_g/dt for s in steps]),
                                  np.array([s.cno_heat_erg_g/dt for s in steps]),
                                  np.array([s.reaction_neutrino_erg_g/dt for s in steps]),state.be7_capture_sha256,
                                  state.uniform_spectators)
        trial=updated; trial_x=new_x
    raise BurningError("coupled burn/structure did not converge; retry smaller dt")

def _spectator_digest(records):
    return hashlib.sha256(json.dumps(records,sort_keys=True,separators=(",",":"),
                                     ensure_ascii=True,allow_nan=False).encode("ascii")).hexdigest()


def make_checkpoint(state: EvolutionState, configuration_id: str):
    """JSON checkpoint. Caller freezes configuration (including opacity law).

    A configuration ID must be supplied again at restart; this deliberately
    does not deserialize executable user-provided callbacks. An explicit
    uniform spectator inventory is recorded in schema 4; active-only states
    retain schema 3 for compatibility.
    """
    if not isinstance(configuration_id,str) or not configuration_id.strip():
        raise ValueError("nonempty configuration ID required")
    def record(obj):
        return {f.name:(getattr(obj,f.name).tolist() if isinstance(getattr(obj,f.name),np.ndarray)
                        else getattr(obj,f.name)) for f in fields(obj)}
    data=record(state)
    data["profile"]=record(state.profile)
    data["energy"]=record(state.energy) if state.energy is not None else None
    schema=3
    if state.uniform_spectators:
        schema=4
        data["uniform_spectators"]=[record(sp) for sp in state.uniform_spectators]
        data["uniform_spectator_sha256"]=_spectator_digest(data["uniform_spectators"])
    else:
        del data["uniform_spectators"]
    return json.dumps({"schema":schema,"configuration_id":configuration_id,
                       "rate_sha256":_DATA["rate_sha256"],"state":data},allow_nan=False)


def restore_checkpoint(text,configuration_id):
    data=json.loads(text)
    if (data.get("schema") not in (1,2,3,4) or data.get("configuration_id")!=configuration_id
        or not isinstance(configuration_id,str) or not configuration_id.strip()
        or data.get("rate_sha256")!=_DATA["rate_sha256"]):
        raise ValueError("incompatible evolution checkpoint")
    s=data["state"]
    if data["schema"] in (1,2):
        if "be7_capture_sha256" in s:
            raise ValueError("unexpected Be7 source in legacy checkpoint")
    elif "be7_capture_sha256" not in s:
        raise ValueError("Be7 source absent from v3/v4 checkpoint")
    if data["schema"]==4:
        reservoir=s.get("uniform_spectators")
        if not isinstance(reservoir,list) or not reservoir:
            raise ValueError("uniform spectator inventory absent from v4 checkpoint")
        if s.pop("uniform_spectator_sha256",None)!=_spectator_digest(reservoir):
            raise ValueError("uniform spectator inventory checksum mismatch")
        try:
            s["uniform_spectators"]=tuple(SpectatorIsotope(**sp) for sp in reservoir)
        except TypeError as exc:
            raise ValueError("invalid uniform spectator inventory") from exc
    elif "uniform_spectators" in s or "uniform_spectator_sha256" in s:
        raise ValueError("unexpected spectator inventory in legacy checkpoint")
    # The old v1 checkpoint was gas-only and did not encode the EOS.
    # v2 explicitly binds the thermodynamic model; do not silently default.
    if data["schema"]==1:
        if "eos" in s["profile"]:
            raise ValueError("unexpected EOS in legacy checkpoint")
    elif "eos" not in s["profile"]:
        raise ValueError("EOS absent from v2/v3/v4 checkpoint")
    s["profile"]=MassProfile(**s["profile"])
    if s["energy"] is not None:
        s["energy"]=EnergyLedger(**s["energy"])
        if not all(math.isfinite(getattr(s["energy"],f.name)) for f in fields(EnergyLedger)):
            raise ValueError("nonfinite checkpoint ledger")
    return EvolutionState(**s)


@dataclass(frozen=True)
class EvolutionTrack:
    states: tuple[EvolutionState,...]
    status: str
    rejected_steps: int
    diagnostic: str | None

    @property
    def cumulative_energy_residual(self):
        ls=[s.energy for s in self.states[1:] if s.energy is not None]
        if not ls:
            return None
        return abs(math.fsum(l.unexplained_erg for l in ls))/max(abs(math.fsum(l.nuclear_erg for l in ls)),1e-12)


def evolve(initial,boundary,scales,opacity,*,duration_s,initial_step_s,min_step_s,
           max_steps,screening,**solver_options):
    """Adaptive proposal/retry, never continue from a rejected state.

    Return a reason distinct from successful core depletion. No extrapolation
    past unsupported burning/structure domains.
    """
    duration=positive(duration_s,"duration")
    step=positive(initial_step_s,"initial step")
    minimum=positive(min_step_s,"minimum step")
    if minimum>step or not isinstance(max_steps,int) or isinstance(max_steps,bool) or max_steps<1:
        raise ValueError("invalid timestep policy")
    end=initial.age_s+duration
    if not math.isfinite(end) or end<=initial.age_s:
        raise ValueError("invalid end time")
    return _evolve_progress([initial],0,step,end,minimum,max_steps,boundary,
                            scales,opacity,screening,solver_options)


def _evolve_progress(history,rejected,step,end,minimum,max_steps,boundary,scales,
                     opacity,screening,solver_options,on_accept=None):
    # The durable driver and the in-memory driver share the exact same
    # acceptance, retry, step-growth, and termination logic.
    for _ in range(len(history)-1,max_steps):
        old=history[-1]
        if old.central_hydrogen<=1e-4:
            return EvolutionTrack(tuple(history),"core_h_depleted",rejected,None)
        if old.age_s>=end:
            return EvolutionTrack(tuple(history),"end_time",rejected,None)
        remaining=end-old.age_s
        proposal=min(step,remaining)
        physical_floor=_quasistatic_minimum(old.profile,boundary.mass_g)
        # Try the original proposal first: a core-depleting step is a
        # valid terminal event even if its remaining interval is too short.
        # Only discard a nondepleting stranded candidate after integration.
        # The user's minimum limits retries, not a final clipped step. A
        # physically too-short whole interval must still go through advance.
        floor=max(min(minimum,remaining),physical_floor)
        endpoint_tried=proposal==remaining
        while True:
            try:
                new=advance(old,boundary,scales,opacity,proposal,screening=screening,**solver_options)
                tail=end-new.age_s
                if tail<0:
                    raise BurningError("integrated step exceeds requested end interval")
                rounded_endpoint=tail==0 and proposal!=remaining
                short_tail=tail>0 and tail<_quasistatic_minimum(new.profile,boundary.mass_g)
                if new.central_hydrogen>1e-4 and (rounded_endpoint or short_tail):
                    # Inspect the tail in the same representable age
                    # coordinates as advance, using the updated structure.
                    # Never append a nondepleting stranded candidate.
                    if not endpoint_tried:
                        rejected+=1
                        proposal=remaining
                        endpoint_tried=True
                        continue
                    if rounded_endpoint:
                        raise BurningError("integrated step does not match requested end interval")
                    raise BurningError("candidate leaves a non-quasi-static endpoint tail")
                break
            except (BurningError,StructureError) as exc:
                rejected+=1
                if (not endpoint_tried and proposal<remaining
                    and end-(old.age_s+proposal)<physical_floor):
                    # The original attempt failed and its planned tail could
                    # not reach the endpoint from this structure. Preserve
                    # the one bounded full-interval attempt before shrinking.
                    proposal=remaining
                    endpoint_tried=True
                    continue
                retry=max(proposal/2,floor)
                if retry>=proposal or old.age_s+retry<=old.age_s:
                    return EvolutionTrack(tuple(history),"rejected",rejected,str(exc))
                proposal=retry
        history.append(new)
        step=min(step*1.5,proposal*1.5)
        if on_accept is not None:
            on_accept(new,rejected,step)
    last=history[-1]
    reason=("core_h_depleted" if last.central_hydrogen<=1e-4 else
            "end_time" if last.age_s>=end else "max_steps")
    return EvolutionTrack(tuple(history),reason,rejected,None)



def evolve_durable(initial,boundary,scales,opacity,*,checkpoint_dir,configuration_id,
                   duration_s,initial_step_s,min_step_s,max_steps,screening,
                   source_files=None,resume=False,expected_tip=None,
                   tolerance=1e-7,points=1001,max_iterations=12,
                   iteration_tolerance=1e-6,be7_capture=None):
    """Run the same adaptive evolution with a durable accepted-step journal.

    Start with an EvolutionState in a new directory, or pass initial=None and
    resume=True with the identical frozen configuration. See mass-evolution.md
    for source identity, backup and interruption semantics. External opacity
    callables require a caller-supplied source file and configuration ID.
    """
    from .evolution_checkpoint import run_durable
    return run_durable(initial,boundary,scales,opacity,checkpoint_dir=checkpoint_dir,
        configuration_id=configuration_id,duration_s=duration_s,
        initial_step_s=initial_step_s,min_step_s=min_step_s,max_steps=max_steps,
        screening=screening,source_files=source_files,resume=resume,
        expected_tip=expected_tip,solver_options=dict(tolerance=tolerance,
        points=points,max_iterations=max_iterations,
        iteration_tolerance=iteration_tolerance,be7_capture=be7_capture))
