"""Bounded real hot-star checkpoint/restore control (no physical star claim)."""
import argparse
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time

import numpy as np

from stel_evo.evolution import (evolve, evolve_durable, initialize, make_checkpoint)
from stel_evo.evolution_checkpoint import checkpoint_summary
from stel_evo.hydrogen import Abundances
from stel_evo.mass_structure import MassBoundary, solve_mass_structure
from stel_evo.microphysics import K_B_CGS, M_U_CGS, G_CGS, ConstantOpacity
from stel_evo.structure import Scales
from verify_structure import independent_convective


POLICY = dict(duration_s=3.1e12,initial_step_s=1e12,min_step_s=1e11,
              max_steps=3,screening="none",tolerance=1e-5,points=201)
CONFIG = "hot-fixed-mass-durable-control-v1"


def configuration():
    """Same manufactured, finite n=1.5 control as test_mass_evolution."""
    mix=Abundances.from_mass_fractions({"p":.7,"he4":.28,"c12":.003,"n14":.001,"o16":.016})
    rho0,T0=100.,15e6
    P0=K_B_CGS*T0*rho0/(M_U_CGS*mix.mu)
    r0=math.sqrt(2.5*P0/(4*math.pi*G_CGS*rho0**2))
    m0=4*math.pi*rho0*r0**3
    _,profile=independent_convective()
    theta=profile[-1,1]
    boundary=MassBoundary(m0*profile[-1,0],P0*theta**2.5,T0*theta)
    scales=Scales(rho0,T0,10.)
    opacity=ConstantOpacity(1e4)
    return mix,boundary,scales,opacity


def initial_state():
    mix,b,s,o=configuration()
    p=solve_mass_structure(b,s,mix,o,lambda _:10.,tolerance=1e-5,points=201)
    initial=initialize(b,s,mix,o,shells=2,screening="none",
                       initial_profile=p,tolerance=1e-5,points=201)
    return initial,b,s,o


def interrupt_worker(directory):
    # Terminate the actual process after the first successful physical step.
    # Write a truncated, uncommitted generation to simulate a torn write.
    from stel_evo import evolution_checkpoint as journal
    original=journal._write_entry

    def interrupted(path,index,payload):
        digest=original(path,index,payload)
        if index==1:
            (path/".pending-interrupted-control").write_bytes(b'{"incomplete":')
            os._exit(77)
        return digest

    journal._write_entry=interrupted
    initial,b,s,o=initial_state()
    evolve_durable(initial,b,s,o,checkpoint_dir=directory,
                   configuration_id=CONFIG,**POLICY)
    raise AssertionError("interruption not reached")


def resume_worker(directory, expected_tip):
    _,b,s,o=configuration()
    from stel_evo import evolution_checkpoint as journal
    original=journal._write_entry
    write_times=[]
    def measured(path,index,payload):
        t=time.perf_counter()
        digest=original(path,index,payload)
        write_times.append(time.perf_counter()-t)
        return digest
    journal._write_entry=measured
    try:
        track=evolve_durable(None,b,s,o,checkpoint_dir=directory,
              configuration_id=CONFIG,resume=True,expected_tip=expected_tip,**POLICY)
    finally:
        journal._write_entry=original
    assert track.status=="end_time"
    print(json.dumps({"per_generation_write_wall_s":write_times}))


def verify(root):
    root=Path(root).resolve()
    root.mkdir(parents=True,exist_ok=False)
    first=root/"original work directory"
    first.mkdir()
    source=first/"journal"
    initial,b,s,o=initial_state()
    start=time.perf_counter()
    direct=evolve(initial,b,s,o,**POLICY)
    plain_s=time.perf_counter()-start
    assert direct.status=="end_time" and len(direct.states)==4
    child=subprocess.run([sys.executable,str(Path(__file__).resolve()),
                          "--interrupt-worker",str(source)],cwd=first,check=False)
    assert child.returncode==77
    before=checkpoint_summary(source)
    assert before["status"]=="interrupted" and before["accepted_steps"]==1
    backup=root/"independent backup"
    # Copy only committed entries, including all history; temporary data and
    # advisory lock files are not part of the portable artifact.
    backup.mkdir()
    for path in source.glob("*.json"):
        shutil.copy2(path,backup/path.name)
    # The test must not be able to resume from the original pathname.
    first.rename(root/"unavailable old directory")
    assert not source.exists()
    restored_dir=root/"fresh work directory"
    shutil.copytree(backup,restored_dir)
    start=time.perf_counter()
    copied=checkpoint_summary(restored_dir)
    restore_s=time.perf_counter()-start
    assert copied==before

    # A second process in a clean directory has no initialized stellar
    # state in memory. Only the checkpoint and frozen inputs are available.
    child=subprocess.run([sys.executable,str(Path(__file__).resolve()),
                          "--resume-worker",str(restored_dir),
                          "--expected-tip",before["tip_sha256"]],
                         cwd=restored_dir,check=True,capture_output=True,text=True)
    write_times=json.loads(child.stdout)["per_generation_write_wall_s"]
    resumed=evolve_durable(None,b,s,o,checkpoint_dir=restored_dir,
                           configuration_id=CONFIG,resume=True,**POLICY)
    assert resumed.status==direct.status and resumed.rejected_steps==direct.rejected_steps
    assert len(resumed.states)==len(direct.states)
    # Cross-process numerical arrays (same installed solver/options) must meet
    # the existing hot-control scientific limits, and the adaptive schedule
    # and every serialized state must agree exactly on this reference run.
    for expected,actual in zip(direct.states,resumed.states):
        assert make_checkpoint(actual,CONFIG)==make_checkpoint(expected,CONFIG)
        np.testing.assert_array_equal(actual.shell_mass_fractions,expected.shell_mass_fractions)
    assert resumed.cumulative_energy_residual==direct.cumulative_energy_residual
    after=checkpoint_summary(restored_dir)
    assert after["accepted_steps"]==3 and after["status"]=="end_time"
    assert evolve_durable(None,b,s,o,checkpoint_dir=restored_dir,
                          configuration_id=CONFIG,resume=True,**POLICY).status=="end_time"
    assert after==checkpoint_summary(restored_dir)
    return dict(interrupted_after_steps=before["accepted_steps"],
                accepted_steps=after["accepted_steps"],rejected_steps=after["rejected_steps"],
                status=after["status"],ages_s=[x.age_s for x in resumed.states],
                exact_state_roundtrip=True,cumulative_energy_residual=resumed.cumulative_energy_residual,
                max_step_energy_residual=max(x.energy.relative_residual for x in resumed.states[1:]),
                plain_evolution_wall_s=plain_s,restore_verify_wall_s=restore_s,
                per_generation_write_wall_s=write_times,
                committed_bytes=sum(p.stat().st_size for p in restored_dir.glob("*.json")),
                digest=after["tip_sha256"])


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir",type=Path)
    parser.add_argument("--interrupt-worker",type=Path,help=argparse.SUPPRESS)
    parser.add_argument("--resume-worker",type=Path,help=argparse.SUPPRESS)
    parser.add_argument("--expected-tip",help=argparse.SUPPRESS)
    args=parser.parse_args()
    if args.interrupt_worker:
        interrupt_worker(args.interrupt_worker)
    elif args.resume_worker:
        resume_worker(args.resume_worker,args.expected_tip)
    else:
        if args.output_dir is None:
            parser.error("--output-dir is required and must not exist")
        print(json.dumps(verify(args.output_dir),indent=2))
