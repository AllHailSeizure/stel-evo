"""Durable journal controls with actual interrupted multi-step evolution."""
import json
from pathlib import Path

import pytest

from stel_evo import evolution_checkpoint as journal
from stel_evo.evolution import evolve_durable, make_checkpoint
from stel_evo.hydrogen import BurningError
from stel_evo.microphysics import ConstantOpacity
from verify_evolution_checkpoint import (CONFIG, POLICY,
                                         initial_state, verify)


@pytest.fixture(scope="module")
def model():
    return initial_state()


def run(initial,model,directory,**overrides):
    _,b,s,o=model
    params={**POLICY,**overrides}
    opacity=params.pop("opacity",o)
    config=params.pop("configuration_id",CONFIG)
    return evolve_durable(initial,b,s,opacity,checkpoint_dir=directory,
                          configuration_id=config,**params)


def test_real_process_interruption_and_clean_environment(tmp_path):
    result=verify(tmp_path/"checkpoint experiment")
    assert result["accepted_steps"]==3
    assert result["ages_s"]==[0.,1e12,2.5e12,3.1e12]
    assert result["exact_state_roundtrip"]
    assert result["max_step_energy_residual"]<=1e-5
    assert result["cumulative_energy_residual"]<=1e-5


def test_failure_during_rename_rolls_back_to_committed_checkpoint(tmp_path,model,monkeypatch):
    destination=tmp_path/"journal with spaces"
    original=journal.os.replace

    def disk_failure(src,dst):
        if Path(dst).name=="000000000001.json":
            raise OSError("injected storage failure before commit")
        return original(src,dst)

    with monkeypatch.context() as m:
        m.setattr(journal.os,"replace",disk_failure)
        with pytest.raises(OSError,match="storage failure"):
            run(model[0],model,destination)
    before=journal.checkpoint_summary(destination)
    assert before["accepted_steps"]==0 and before["status"]=="interrupted"
    assert not list(destination.glob(".pending-*"))
    resumed=run(None,model,destination,resume=True,expected_tip=before["tip_sha256"])
    assert resumed.status=="end_time" and len(resumed.states)==4
    assert journal.checkpoint_summary(destination)["accepted_steps"]==3


def test_rejected_terminal_retries_not_accepted_and_resume_idempotent(tmp_path,model):
    destination=tmp_path/"reject"
    kwargs=dict(duration_s=1.,initial_step_s=1.,min_step_s=.25,max_steps=2)
    track=run(model[0],model,destination,**kwargs)
    # The shared endpoint scheduler now rejects at the physical timestep
    # floor instead of retrying two doomed, even shorter proposals.
    from stel_evo.evolution import evolve
    direct=evolve(*model,**{**POLICY,**kwargs})
    assert track.status==direct.status=="rejected"
    assert track.rejected_steps==direct.rejected_steps==1
    assert len(track.states)==1 and track.diagnostic==direct.diagnostic
    before=journal.checkpoint_summary(destination)
    assert before["accepted_steps"]==0 and before["generations"]==2
    resumed=run(None,model,destination,resume=True,**kwargs)
    assert resumed.status==track.status and resumed.diagnostic==track.diagnostic
    assert resumed.rejected_steps==track.rejected_steps
    assert journal.checkpoint_summary(destination)==before


@pytest.fixture
def initial_only(tmp_path,model,monkeypatch):
    path=tmp_path/"initial"
    def stop(*args,**kwargs):
        raise KeyboardInterrupt()
    with monkeypatch.context() as m:
        m.setattr(journal,"_evolve_progress",stop)
        with pytest.raises(KeyboardInterrupt):
            run(model[0],model,path)
    return path


@pytest.mark.parametrize("override",[
    {"configuration_id":"different"}, {"duration_s":2e12}, {"initial_step_s":2e12},
    {"min_step_s":2e11}, {"max_steps":4}, {"screening":"weak_debye"},
    {"points":301}, {"tolerance":2e-5}, {"max_iterations":13},
    {"iteration_tolerance":2e-6}, {"opacity":ConstantOpacity(2e4)},
])
def test_changed_frozen_configuration_rejected(initial_only,model,override):
    with pytest.raises(ValueError,match="incompatible"):
        run(None,model,initial_only,resume=True,**override)


def test_source_and_solver_identity_mismatch(tmp_path,model,monkeypatch):
    path=tmp_path/"source-journal"
    source=tmp_path/"opacity.txt"
    source.write_text("v1",encoding="utf-8")
    external=lambda _:1e4
    with monkeypatch.context() as m:
        m.setattr(journal,"_evolve_progress",lambda *a,**k: (_ for _ in ()).throw(KeyboardInterrupt()))
        with pytest.raises(KeyboardInterrupt):
            run(model[0],model,path,opacity=external,source_files={"opacity":source})
    with pytest.raises(ValueError,match="source_files"):
        run(None,model,path,resume=True,opacity=external)
    source.write_text("v2",encoding="utf-8")
    with pytest.raises(ValueError,match="incompatible"):
        run(None,model,path,resume=True,opacity=external,source_files={"opacity":source})
    source.write_text("v1",encoding="utf-8")
    monkeypatch.setattr(journal,"_solver_identity",lambda: {"changed":True})
    with pytest.raises(ValueError,match="incompatible"):
        run(None,model,path,resume=True,opacity=external,source_files={"opacity":source})


def test_corruption_and_missing_generations_fail_closed(initial_only,model):
    initial=initial_only/"000000000000.json"
    raw=initial.read_bytes()
    item=json.loads(raw)
    item["payload"]["state"]["state"]["age_s"]=99
    initial.write_bytes(journal._canonical(item))
    with pytest.raises(ValueError,match="invalid checkpoint generation"):
        journal.checkpoint_summary(initial_only)
    initial.write_bytes(raw)
    (initial_only/"000000000002.json").write_bytes(raw)
    with pytest.raises(ValueError,match="generation gap"):
        journal.checkpoint_summary(initial_only)
    (initial_only/"000000000002.json").unlink()
    with pytest.raises(ValueError,match="tip differs"):
        run(None,model,initial_only,resume=True,expected_tip="0"*64)
    with pytest.raises(ValueError,match="existing run"):
        run(model[0],model,initial_only)


def test_process_lock_and_uncommitted_temporary_ignored(initial_only,model):
    before=journal.checkpoint_summary(initial_only)
    (initial_only/".pending-torn").write_bytes(b'{"truncated"')
    assert journal.checkpoint_summary(initial_only)==before
    with journal._locked(initial_only):
        with pytest.raises(OSError,match="locked"):
            journal.checkpoint_summary(initial_only)


def test_retry_state_restarts_and_preserves_cumulative_rejections(tmp_path,model,monkeypatch):
    # Inject a single failure of the first full proposal, repeatable from the
    # initial accepted state; actual physical accepted steps use real solver.
    from stel_evo import evolution
    original=evolution.advance
    def reject_first_full(state,b,s,o,duration_s,**kw):
        if state.age_s==0 and duration_s==POLICY["initial_step_s"]:
            raise BurningError("deterministic test rejection")
        return original(state,b,s,o,duration_s,**kw)
    monkeypatch.setattr(evolution,"advance",reject_first_full)
    direct=evolution.evolve(*model,**POLICY)
    assert direct.rejected_steps==1
    path=tmp_path/"retry"
    original_write=journal._write_entry
    def interrupted(directory,index,payload):
        result=original_write(directory,index,payload)
        if index==1:
            raise KeyboardInterrupt()
        return result
    with monkeypatch.context() as m:
        m.setattr(journal,"_write_entry",interrupted)
        with pytest.raises(KeyboardInterrupt):
            run(model[0],model,path)
    assert journal.checkpoint_summary(path)["rejected_steps"]==1
    recovered=run(None,model,path,resume=True)
    assert recovered.rejected_steps==direct.rejected_steps==1
    assert recovered.status==direct.status
    assert [make_checkpoint(x,CONFIG) for x in recovered.states]==[
        make_checkpoint(x,CONFIG) for x in direct.states]



def test_durable_endpoint_recovery_does_not_commit_stranded_tail(tmp_path,model,monkeypatch):
    # Real manufactured hot-star control: the last 1 second would be below
    # the unchanged physical floor. The shared scheduler integrates the
    # entire admissible interval, then recovery must not advance it again.
    from stel_evo import evolution
    target=1e12+1
    policy=dict(duration_s=target,initial_step_s=1e12,min_step_s=1.,max_steps=4)
    direct=evolution.evolve(*model,**{**POLICY,**policy})
    assert direct.status=="end_time" and direct.rejected_steps==0
    assert [state.age_s for state in direct.states]==[0.,target]
    assert direct.states[-1].energy.relative_residual<=1e-5
    assert direct.states[-1].central_hydrogen<model[0].central_hydrogen
    directory=tmp_path/"endpoint recovery"
    original_write=journal._write_entry
    def interrupt_after_accept(path,index,payload):
        digest=original_write(path,index,payload)
        if index==1:
            raise KeyboardInterrupt()
        return digest
    with monkeypatch.context() as m:
        m.setattr(journal,"_write_entry",interrupt_after_accept)
        with pytest.raises(KeyboardInterrupt):
            run(model[0],model,directory,**policy)
    before=journal.checkpoint_summary(directory)
    assert before["last_age_s"]==target
    assert before["accepted_steps"]==1 and before["rejected_steps"]==0
    assert before["status"]=="interrupted"
    def no_duplicate_step(*args,**kwargs):
        pytest.fail("resume tried to integrate an already accepted endpoint")
    monkeypatch.setattr(evolution,"advance",no_duplicate_step)
    recovered=run(None,model,directory,resume=True,expected_tip=before["tip_sha256"],**policy)
    assert recovered.status==direct.status
    assert recovered.rejected_steps==direct.rejected_steps
    assert [make_checkpoint(x,CONFIG) for x in recovered.states]==[
        make_checkpoint(x,CONFIG) for x in direct.states]
    assert recovered.cumulative_energy_residual==direct.cumulative_energy_residual
    final=journal.checkpoint_summary(directory)
    assert final["accepted_steps"]==1 and final["generations"]==3
    assert final["last_age_s"]==target and final["status"]=="end_time"
