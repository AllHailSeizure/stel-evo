"""Endpoint planning must preserve actual burning/structure acceptance gates."""
from types import SimpleNamespace

import numpy as np
import pytest

import stel_evo.evolution as evolution
from stel_evo.hydrogen import BurningError
from stel_evo.mass_structure import solve_mass_structure
from stel_evo.microphysics import G_CGS
from verify_mass_evolution import fixture


def test_manufactured_endpoint_and_short_interval():
    mix,boundary,scales,opacity=fixture()
    kw=dict(tolerance=1e-5,points=101)
    profile=solve_mass_structure(boundary,scales,mix,opacity,lambda _:10.,**kw)
    initial=evolution.initialize(boundary,scales,mix,opacity,shells=2,
                                 screening="none",initial_profile=profile,**kw)
    target=1e12+1
    tracks=[evolution.evolve(initial,boundary,scales,opacity,duration_s=target,
                             initial_step_s=step,min_step_s=1.,max_steps=4,
                             screening="none",**kw) for step in (1e12,target)]
    for track,rejected in zip(tracks,(1,0)):
        assert track.status=="end_time",track.diagnostic
        assert [s.age_s for s in track.states]==[0,target]
        assert track.rejected_steps==rejected
        assert track.states[-1].energy.relative_residual<=1e-5
        assert track.states[-1].central_hydrogen<initial.central_hydrogen
    np.testing.assert_array_equal(tracks[0].states[-1].shell_mass_fractions,
                                  tracks[1].states[-1].shell_mass_fractions)
    assert tracks[0].states[-1].energy==tracks[1].states[-1].energy
    short=evolution.evolve(initial,boundary,scales,opacity,duration_s=1.,
                           initial_step_s=1.,min_step_s=1.,max_steps=4,
                           screening="none",**kw)
    assert short.status=="rejected" and short.states==(initial,)
    assert "not quasi-static" in short.diagnostic


def synthetic_state(age=0.,radius=1.):
    return SimpleNamespace(age_s=age,central_hydrogen=.7,
                           profile=SimpleNamespace(radius_surface_cm=radius))


def run_scheduler(monkeypatch,*,target,step,minimum=1.,limit=float("inf"),
                  radius=1.,age=0.,max_steps=10):
    # Unit radius and GM=1 give a 100 s quasi-static floor. The fake integrator
    # separately enforces this and a manufactured upper acceptance bound.
    initial=synthetic_state(age)
    boundary=SimpleNamespace(mass_g=1/G_CGS)
    attempts=[]
    def integrate(old,boundary,scales,opacity,dt,**kwargs):
        attempts.append((old.age_s,dt))
        if dt<100*old.profile.radius_surface_cm**1.5:
            raise BurningError("not quasi-static")
        if dt>limit:
            raise BurningError("manufactured physical upper step bound")
        assert old.age_s+dt>old.age_s
        return synthetic_state(old.age_s+dt,radius)
    monkeypatch.setattr(evolution,"advance",integrate)
    result=evolution.evolve(initial,boundary,None,None,duration_s=target,
                            initial_step_s=step,min_step_s=minimum,
                            max_steps=max_steps,screening="none")
    return result,attempts


def test_endpoint_retries_two_steps_from_same_state(monkeypatch):
    track,calls=run_scheduler(monkeypatch,target=250.,step=249.,limit=150.)
    assert track.status=="end_time"
    assert calls==[(0.,249.),(0.,250.),(0.,125.),(125.,125.)]
    assert [s.age_s for s in track.states]==[0.,125.,250.]
    assert track.rejected_steps==2


def test_updated_radius_cannot_strand_tail(monkeypatch):
    track,calls=run_scheduler(monkeypatch,target=301.,step=200.,radius=1.02)
    assert track.status=="end_time"
    assert calls==[(0.,200.),(0.,301.)]
    assert [s.age_s for s in track.states]==[0.,301.]


def test_minimum_limits_endpoint_retry(monkeypatch):
    track,calls=run_scheduler(monkeypatch,target=250.,step=249.,minimum=140.,limit=150.)
    assert track.status=="end_time"
    assert calls==[(0.,249.),(0.,250.),(0.,140.),(140.,110.)]
    assert [s.age_s for s in track.states]==[0.,140.,250.]


def test_unreachable_endpoint_no_partial_commit(monkeypatch):
    track,calls=run_scheduler(monkeypatch,target=150.,step=120.,limit=120.)
    assert track.status=="rejected"
    assert [s.age_s for s in track.states]==[0.]
    assert track.diagnostic


def test_valid_original_step_sequence_unchanged(monkeypatch):
    track,calls=run_scheduler(monkeypatch,target=600.,step=200.)
    assert track.status=="end_time"
    assert calls==[(0.,200.),(200.,300.),(500.,100.)]


@pytest.mark.parametrize("proposal",[192.,225.])
def test_large_age_tail_uses_representable_time(monkeypatch,proposal):
    age=float(2**58)  # ULP 64 seconds; 225 s rounds up to the endpoint.
    track,calls=run_scheduler(monkeypatch,target=256.,step=proposal,age=age)
    assert track.status=="end_time"
    assert calls==[(age,proposal),(age,256.)]
    assert track.states[-1].age_s==age+256.


def test_expansion_endpoint_failure_repartitions_without_committing_trial(monkeypatch):
    track,calls=run_scheduler(monkeypatch,target=301.,step=200.,radius=1.02,limit=200.)
    assert track.status=="end_time"
    assert calls==[(0.,200.),(0.,301.),(0.,150.5),(150.5,150.5)]
    assert [s.age_s for s in track.states]==[0.,150.5,301.]
    assert track.rejected_steps==2


def test_core_depletion_does_not_require_reaching_end(monkeypatch):
    initial=synthetic_state()
    boundary=SimpleNamespace(mass_g=1/G_CGS)
    calls=[]
    def integrate(old,boundary,scales,opacity,dt,**kwargs):
        calls.append(dt)
        result=synthetic_state(old.age_s+dt,1.02)
        result.central_hydrogen=1e-5
        return result
    monkeypatch.setattr(evolution,"advance",integrate)
    track=evolution.evolve(initial,boundary,None,None,duration_s=301.,
                            initial_step_s=200.,min_step_s=1.,max_steps=4,
                            screening="none")
    assert track.status=="core_h_depleted"
    assert calls==[200.]
    assert track.rejected_steps==0


def test_short_tail_must_not_skip_core_depleting_original_proposal(monkeypatch):
    # A valid 120 s proposal reaches the core event before a 150 s end,
    # which makes the 30 s remaining physical tail irrelevant. Enlarging
    # before checking depletion would skip this admissible terminal step.
    initial=synthetic_state()
    boundary=SimpleNamespace(mass_g=1/G_CGS)
    calls=[]
    def integrate(old,boundary,scales,opacity,dt,**kwargs):
        calls.append(dt)
        if dt<100 or dt>120:
            raise BurningError("manufactured physical step bounds")
        result=synthetic_state(old.age_s+dt)
        if dt==120:
            result.central_hydrogen=1e-5
        return result
    monkeypatch.setattr(evolution,"advance",integrate)
    track=evolution.evolve(initial,boundary,None,None,duration_s=150.,
                            initial_step_s=120.,min_step_s=1.,max_steps=4,
                            screening="none")
    assert track.status=="core_h_depleted"
    assert calls==[120.]
    assert [s.age_s for s in track.states]==[0.,120.]
    assert track.rejected_steps==0


def test_short_original_below_physical_floor_can_try_admissible_endpoint(monkeypatch):
    track,calls=run_scheduler(monkeypatch,target=150.,step=80.)
    assert track.status=="end_time"
    assert calls==[(0.,80.),(0.,150.)]
    assert [s.age_s for s in track.states]==[0.,150.]
    assert track.rejected_steps==1
