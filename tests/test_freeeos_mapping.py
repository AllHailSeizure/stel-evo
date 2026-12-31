import math

import numpy as np
import pytest

from stel_evo.freeeos_mapping import (
    AMU_MEV,ATOMIC_MASS_U,CHARGES,FrozenFreeEosMixture,unsupported_inventory,
)
from stel_evo.hydrogen import A,Z,MASS_EXCESS,SPECIES,Abundances


def test_mass_weighted_isotope_to_element_conversion():
    a=Abundances.from_mass_fractions({"p":.6,"d":.1,"he3":.05,"he4":.23,"c12":.01,"c13":.01})
    m=FrozenFreeEosMixture(a)
    # Independent expression: mass excess per baryonic mass plus 1 u.
    correction=1+sum(x*me/(aa*AMU_MEV) for x,me,aa in zip(a.X,MASS_EXCESS,A))
    assert m.atomic_mass_factor==pytest.approx(correction,rel=1e-15)
    assert m.eps[:3]==pytest.approx([(.6+.1/2)/correction,(.05/3+.23/4)/correction,
                                   (.01/12+.01/13)/correction])
    assert np.all(np.array(m.eps[3:])==0)
    assert math.fsum((q+1)*v for q,v in zip(CHARGES,m.eps))*correction==pytest.approx(1/a.mu)
    assert math.fsum(q*v for q,v in zip(CHARGES,m.eps))*correction==pytest.approx(a.electron_fraction)
    assert sum(x*m_i/aa for x,m_i,aa in zip(a.X,ATOMIC_MASS_U,A))==pytest.approx(correction)


@pytest.mark.parametrize("species",["li7","be7","b8","f17"])
def test_unsupported_network_species_never_lumped_or_dropped(species):
    a=Abundances.from_mass_fractions({"p":.7,"he4":.3-1e-15,species:1e-15})
    assert unsupported_inventory(a)=={species:1e-15}
    with pytest.raises(ValueError,match=species):
        FrozenFreeEosMixture(a)


def test_fixed_mixture_density_and_specific_thermodynamic_chain_rules():
    m=FrozenFreeEosMixture(Abundances.from_mass_fractions({"p":.7,"he4":.28,"c12":.003,"n14":.001,"o16":.016}))
    r=100.
    atomic=m.density_to_atomic_reference(r)
    assert m.density_to_baryonic(atomic)==pytest.approx(r)
    # An arbitrary fixed-composition potential's Maxwell normalized
    # derivative and energy units must remain invariant.
    e,derivative,p=1e14,-1e12,1e16
    assert m.specific_to_baryonic(e)==pytest.approx(e*m.atomic_mass_factor)
    assert r*r*m.specific_density_derivative_to_baryonic(derivative)/p==pytest.approx(atomic*atomic*derivative/p)
    with pytest.raises(ValueError):
        m.density_to_atomic_reference(0)
    with pytest.raises(ValueError):
        m.specific_to_baryonic(float("nan"))
