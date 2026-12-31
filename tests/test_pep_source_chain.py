"""Source provenance and numerical controls, not stellar acceptance."""
import math
import pytest
from verify_pep_source_chain import (
    historical_integral, historical_ratio, classical_screening, controls, report,
    energy_convention,
)


def test_historical_integral_and_formula_are_supported_by_original_table():
    r=report()
    table=r["table1_radiative_free"]
    assert len(table)==16
    assert max(abs(x["laguerre128"]/x["adaptive"]-1) for x in table)<2e-5
    assert max(abs(x["adaptive_over_printed_minus_one"]) for x in table)<.006
    assert r["original_source_bytes_authenticated"] is False
    assert r["mesa_committed_raw"] is None
    for t in (10.,10.1,12.,14.,15.9,16.):
        assert abs(historical_ratio(t,approximate=True)/historical_ratio(t)-1)<.004
    for bad in (0.,.1,6.,float("nan")):
        with pytest.raises(ValueError):
            historical_integral(bad)
    for bad in (9.99,16.01,float("nan")):
        with pytest.raises(ValueError):
            historical_ratio(bad)
    for bad in (10.,16.):
        with pytest.raises(ValueError):
            controls(bad,100.,.7)


def test_source_shift_and_classical_screen_sign_are_kept_separate(tmp_path):
    r=report()
    samples=r["controls"]
    assert len(samples)==32
    for x in samples:
        assert .32<x["reconstructed_over_printed_minus_one"]<.37
        assert -.064<x["frozen_bare_over_reconstructed_minus_one"]<-.04
        assert .23<x["frozen_bare_over_printed_minus_one"]<.31
        assert x["classical_screen_ratio"]<1
        assert x["frozen_screen_ratio"]==pytest.approx(x["classical_screen_ratio"],rel=1e-8)
    solar=r["kushnir_solar_center_control"]
    assert math.expm1(solar["classical_pair_exponent"])==pytest.approx(.048,abs=.001)
    assert solar["electron_thermal_wavelength_over_debye"]==pytest.approx(.83163,rel=1e-5)
    assert max(x["electron_thermal_wavelength_over_debye"] for x in samples)>1
    assert max(x["electron_classical_occupancy_indicator"] for x in samples)>.5
    for args in ((15.,0.,.7),(15.,100.,1.),(8.,100.,.7)):
        with pytest.raises(ValueError):
            classical_screening(*args)
    p=tmp_path/"fake"
    p.write_bytes(b"not pinned MESA")
    with pytest.raises(ValueError,match="checksum"):
        report(p)


def test_solar_mean_neutrino_energy_not_local_spectrum_and_ppi_ledger():
    r=energy_convention()
    assert r["source_f17_not_listed"]
    assert len(r["rows"])==7
    assert max(abs(x["frozen_minus_printed_mev"]) for x in r["rows"])<.0005
    pep=next(x for x in r["rows"] if x["reaction"]=="pep")
    assert pep["frozen_heat_mev"]==pytest.approx(-.002780767,abs=1e-12)
    chains=r["complete_ppi_chains"]
    assert all(x["gross_mev"]==pytest.approx(26.730968386) for x in chains)
    assert [x["neutrino_mev"] for x in chains]==pytest.approx([.5336,1.7118,2.89])
    assert [x["heat_mev"] for x in chains]==pytest.approx([26.197368386,25.019168386,23.840968386])
