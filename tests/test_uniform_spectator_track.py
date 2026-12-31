"""Explicit reduced track, independent shooting/Radau, inventory/checkpoint controls."""
import json

import numpy as np
import pytest

from stel_evo.evolution import make_checkpoint,restore_checkpoint,advance
from stel_evo.hydrogen import Abundances,mix_shells,remap_shells
from verify_uniform_spectator_track import (SPECTATORS,ACTIVE,compare,fixture,lane_emden)


def test_uniform_spectator_shell_conservation():
    mix=Abundances.from_mass_fractions(ACTIVE,spectators=SPECTATORS)
    other=Abundances.from_mass_fractions({**ACTIVE,"p":.69,"he4":.28},
                                         spectators=SPECTATORS)
    x=np.array([mix.X,other.X])
    old=np.array([0.,1.,3.])
    target=np.array([0.,.3,1.2,3.])
    initial=np.diff(old)@x
    mixed=mix_shells(old,x,np.array([True,True]),uniform_spectators=SPECTATORS)
    mapped=remap_shells(old,x,target,uniform_spectators=SPECTATORS)
    np.testing.assert_allclose(np.diff(old)@mixed,initial,rtol=0,atol=1e-15)
    np.testing.assert_allclose(np.diff(target)@mapped,initial,rtol=0,atol=1e-15)
    np.testing.assert_allclose(mapped.sum(axis=1)+.02,1.,rtol=0,atol=1e-15)
    assert .02*np.diff(old).sum()==pytest.approx(.02*np.diff(target).sum())
    for fn,args in ((mix_shells,(old,x,np.array([True,True]))),
                    (remap_shells,(old,x,target))):
        with pytest.raises(ValueError):
            fn(*args)


def test_independently_matched_uniform_spectator_hot_track_and_restart():
    old,step,report=compare(shells=2,dt=1e12)
    assert report["initial_radius_relative"]<2e-6
    assert report["final_radius_relative"]<2e-6
    assert report["final_temperature_relative"]<2e-6
    assert report["final_density_relative"]<2e-6
    assert report["abundance_absolute"]<1e-9
    assert report["gross_relative"]<2e-5
    assert report["neutrino_relative"]<2e-5
    assert report["luminosity_relative"]<2e-4
    assert report["first_law_residual"]<1e-5
    assert report["hydrogen_change"]<0
    assert step.uniform_spectators==old.uniform_spectators==SPECTATORS
    assert np.allclose(step.shell_mass_fractions.sum(axis=1)+.02,1.,rtol=0,atol=1e-12)
    data=make_checkpoint(step,"uniform-spectator-hot-v1")
    restored=restore_checkpoint(data,"uniform-spectator-hot-v1")
    assert restored.uniform_spectators==SPECTATORS
    np.testing.assert_array_equal(restored.shell_mass_fractions,step.shell_mass_fractions)
    assert restored.energy==step.energy
    # Missing/legacy/malformed spectator inventories must never silently
    # reinterpret the active-only fractions as a whole star.
    for mutate in (lambda d:d["state"].pop("uniform_spectators"),
                   lambda d:d.update(schema=3),
                   lambda d:d["state"].pop("uniform_spectator_sha256"),
                   lambda d:d["state"]["uniform_spectators"][0].update(provenance="changed"),
                   lambda d:d["state"]["uniform_spectators"][0].update(X=.02),
                   lambda d:d["state"]["uniform_spectators"][0].update(Z=11)):
        damaged=json.loads(data)
        mutate(damaged)
        with pytest.raises(ValueError):
            restore_checkpoint(json.dumps(damaged),"uniform-spectator-hot-v1")
    # Actual restart and subsequent step retain the original reservoir.
    _,b,s,opacity=fixture(lane_emden())
    kwargs=dict(screening="none",tolerance=1e-6,points=401,iteration_tolerance=1e-8)
    direct=advance(step,b,s,opacity,1e12,**kwargs)
    resumed=advance(restored,b,s,opacity,1e12,**kwargs)
    assert resumed.uniform_spectators==SPECTATORS
    assert direct.energy==resumed.energy
    np.testing.assert_array_equal(resumed.shell_mass_fractions,direct.shell_mass_fractions)
    assert resumed.central_hydrogen<step.central_hydrogen
