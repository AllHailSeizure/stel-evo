import pytest
from stel_evo.polytropes import solve, physical_profile
from verify_polytropes import measure


def test_frozen_verification():
    measure()


@pytest.mark.parametrize("n",[-1,6,float("nan")])
def test_invalid_index(n):
    with pytest.raises(ValueError):
        solve(n)


def test_truncated_and_unsupported_scaling():
    for s in (solve(1,cutoff=2),solve(5),solve(0)):
        with pytest.raises(ValueError):
            physical_profile(s,1e13,10)
