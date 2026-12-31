"""Offline strict binding-step and distinct history checks."""
from verify_native_two_cell_refinement import binding_step,distinct_refinement


def r(step,history,n):return dict(completed=True,accepted_steps=n,diagnostic=dict(maximum_accepted_tau_step=step,accepted_step_history_sha256=history))


def test_nonbinding_identical_history_not_refinement():
    a=r(.02184545169532559,'same',90);b=r(.02184545169532559,'same',90)
    x=binding_step(a,.25);y=binding_step(b,.125)
    assert not x['qualified_binding'] and not y['qualified_binding'] and not distinct_refinement(a,b,x,y)


def test_two_stricter_binding_distinct_histories_and_steps():
    a=r(.010000000000000009,'different1',103);b=r(.0050000000000000044,'different2',203)
    x=binding_step(a,.01);y=binding_step(b,.005)
    assert x['qualified_binding'] and y['qualified_binding'] and distinct_refinement(a,b,x,y)
    b['accepted_steps']=a['accepted_steps'];assert not distinct_refinement(a,b,x,y)


def test_incomplete_and_excessive_step_reject():
    assert not binding_step({'completed':False},.005)['qualified_binding']
    assert not binding_step(r(.00501,'bad',100),.005)['qualified_binding']
