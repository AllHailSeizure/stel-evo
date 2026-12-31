"""Hot EOS thermodynamics, exact active/spectator composition and strict route."""
import numpy as np
import pytest

from stel_evo.fully_ionized_reference import evaluate_hot_fermi,fermi_moments,invert_hot_fermi_pressure
from stel_evo.hydrogen import Abundances
from stel_evo.ionization_reference import evaluate_ideal_hhe
from stel_evo.microphysics import Composition
from stel_evo.stellar_eos import gas_radiation_density,adiabatic_gradient,specific_internal_energy
from stel_evo.evolution import initialize,make_checkpoint,restore_checkpoint
from verify_hot_fermi_reference import make_report,sample_compositions
from verify_hot_fermi_track import compare,fixture,lane_emden


def test_hot_fermi_independent_grid_and_composition():
    r=make_report();assert r['fermi_integral_probe_count']==107
    assert r['fermi_integral_max_relative']<1e-11
    rows=r['exact_isotope_controls']; assert len(rows)==160
    for key in ('direct_pressure_relative','direct_energy_relative','inversion_relative','charge_neutrality_relative'):
        assert max(x[key] for x in rows)<1e-10
    for key in ('chi_rho_absolute','chi_t_absolute','helmholtz_pressure_relative',
                'helmholtz_entropy_relative','cv_relative','maxwell_scaled','gamma1_isentropic_relative','entropy_const_scaled'):
        assert max(x[key] for x in rows)<1e-7
    assert max(x['electron_pressure_over_classical'] for x in rows)>1.2
    for x in rows:
        if not x['radiation']:
            assert x['gamma1']==pytest.approx(5/3,abs=1e-12)
            assert x['nabla_ad']==pytest.approx(.4,abs=1e-12)
    c=r['composition_derivative_controls'];assert len(c)==18
    for key in ('helmholtz_composition_relative','pressure_composition_relative','energy_composition_relative'):
        assert max(x[key] for x in c)<1e-7


@pytest.mark.parametrize('radiation',[False,True])
def test_pure_hhe_pressure_energy_reference_and_closed_domain(radiation):
    c=sample_compositions()['hhe']
    for rho,t in ((1.,5e6),(200.,5e6),(200.,4e7),(1.,4e7)):
        s=evaluate_hot_fermi(rho,t,c,radiation=radiation)
        f=evaluate_ideal_hhe(rho,t,.7,.3,radiation=radiation,ionization_mode='fully_ionized')
        assert s.pressure_cgs==pytest.approx(f.pressure_cgs,rel=1e-11)
        assert s.internal_energy_erg_g==pytest.approx(f.internal_energy_erg_g-f.ionization_energy_erg_g,rel=1e-11)
        assert invert_hot_fermi_pressure(s.pressure_cgs,t,c,radiation=radiation)==pytest.approx(rho,rel=1e-11)
    with pytest.raises(ValueError): evaluate_hot_fermi(.999,5e6,c,radiation=radiation)
    with pytest.raises(ValueError): evaluate_hot_fermi(200.01,5e6,c,radiation=radiation)
    with pytest.raises(ValueError): evaluate_hot_fermi(1.,4.99e6,c,radiation=radiation)
    with pytest.raises(ValueError): evaluate_hot_fermi(1.,4.01e7,c,radiation=radiation)
    with pytest.raises(TypeError): evaluate_hot_fermi(10.,1e7,Composition(.7,.3,0),radiation=radiation)
    with pytest.raises(ValueError): fermi_moments(3.1)
    with pytest.raises(ValueError): invert_hot_fermi_pressure(1.,1e7,c,radiation=radiation)


def test_opt_in_research_route_keeps_exact_thermal_energy_and_fail_closed():
    c=sample_compositions()['hhe_ne']; t=15e6;rho=100.
    s=evaluate_hot_fermi(rho,t,c,radiation=False)
    assert gas_radiation_density(s.pressure_cgs,t,c,'research_fermi_gas')==pytest.approx(rho,rel=1e-11)
    assert specific_internal_energy(s.pressure_cgs,t,rho,'research_fermi_gas')==pytest.approx(s.internal_energy_erg_g,rel=1e-13)
    assert adiabatic_gradient(s.pressure_cgs,t,'research_fermi_gas')==pytest.approx(.4)
    with pytest.raises(ValueError): specific_internal_energy(s.pressure_cgs,t,.99,'research_fermi_gas')
    with pytest.raises(ValueError): adiabatic_gradient(s.pressure_cgs,4.9e6,'research_fermi_gas')
    with pytest.raises(TypeError):gas_radiation_density(s.pressure_cgs,t,Composition(.7,.28,.02),'research_fermi_gas')
    # Weak screening has not been physically matched to degenerate electrons.
    a,b,sc,op=fixture(lane_emden())
    with pytest.raises(ValueError,match='bare rates'):
        initialize(b,sc,a,op,shells=2,screening='weak_debye',eos='research_fermi_gas',research_uniform_spectators=True)


def test_reduced_hot_fermi_track_and_checkpoint_against_independent_oracle():
    initial,final,r=compare(shells=2,dt=1e12,steps=2)
    assert initial.profile.eos==final.profile.eos=='research_fermi_gas'
    assert r['checkpoint_restarted'] and final.uniform_spectators==initial.uniform_spectators
    for key in ('initial_radius_relative','initial_central_temperature_relative','final_radius_relative',
                'final_temperature_relative','final_density_relative','cumulative_nuclear_relative',
                'cumulative_neutrino_relative','cumulative_emitted_relative','last_interval_luminosity_relative'):
        assert r[key]<1e-5
    assert r['abundance_absolute']<1e-10
    assert r['max_first_law_relative']<1e-5
    assert r['hydrogen_change']<0
    restored=restore_checkpoint(make_checkpoint(final,'fermi-control'),'fermi-control')
    assert restored.profile.eos=='research_fermi_gas'
    assert np.array_equal(restored.shell_mass_fractions,final.shell_mass_fractions)
