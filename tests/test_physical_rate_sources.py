"""Independent integrals, strict source domains and audit fault controls."""
import math

import pytest
from scipy.integrate import quad

from verify_physical_rate_sources import (
    gamow_integral,threshold_rate,sfiii_pep_per_rho_ye,sfiii_be7_per_rho_ye,
    cf88_pp_pep,parse_mesa_raw,mesa_comparison,mesa_screening_metadata,
    create_report,
)


def test_gamow_integral_against_analytic_neutral_moments_and_direct_quad():
    limit=4.
    e=math.exp(-limit)
    moments=[1-e,1-(1+limit)*e,2-(limit*limit+2*limit+2)*e]
    assert gamow_integral(0,limit,.3,.1)==pytest.approx(
        moments[0]+.3*moments[1]+.1*moments[2],rel=1e-13)
    for b in (.5,2.,12.,40.):
        direct=quad(lambda x:(1-.02*x+.004*x*x)*math.exp(-x-b/math.sqrt(x)),
                    0,50,epsabs=0,epsrel=2e-12)[0]
        assert gamow_integral(b,50,-.02,.004)==pytest.approx(direct,rel=1e-12)
    with pytest.raises(ValueError):
        gamow_integral(1,10,-1,0)
    with pytest.raises(ValueError):
        gamow_integral(1,10,-1,.1)


def test_missing_derivatives_are_not_certified_zero():
    with pytest.raises(ValueError,match="derivative unavailable"):
        threshold_rate("n14p",15e6,.1)
    with pytest.raises(ValueError,match="derivative unavailable"):
        threshold_rate("he3he4",15e6,.1)
    r,peak=threshold_rate("n14p",15e6,.1,order=0)
    assert r>0 and .02<peak<.04
    for fn in (sfiii_pep_per_rho_ye,sfiii_be7_per_rho_ye,cf88_pp_pep):
        for bad in (9.9,10.,16.,20.,float("nan")):
            with pytest.raises(ValueError):
                fn(bad)


def test_mesa_raw_parser_and_authentication_faults(tmp_path):
    fixture="""logT 7.0D+00
temp 1.0D+07
r_h1_h1_ec_h2 5.8D-25
r_h1_h1_wk_h2 1.4D-20
done
temp 1.0D+07
r_h1_h1_ec_h2 2.0D+00
"""
    assert parse_mesa_raw(fixture)=={1e7:{"r_h1_h1_ec_h2":5.8e-25,
                                        "r_h1_h1_wk_h2":1.4e-20}}
    with pytest.raises(ValueError,match="duplicate"):
        parse_mesa_raw(fixture.replace("done",""))
    p=tmp_path/"not-authentic"
    p.write_text(fixture)
    with pytest.raises(ValueError,match="checksum"):
        mesa_comparison(p)
    with pytest.raises(ValueError,match="checksum"):
        mesa_screening_metadata(p)


def test_audit_reports_distinct_source_conventions_without_extrapolation():
    report=create_report()
    assert report["sfiii_dataset_bytes_verified"] is False
    assert report["mesa_executable_run_here"] is False
    assert report["mesa_raw_comparisons"] is None
    rows=report["threshold_controls"]
    assert len(rows)==60
    assert sum(r["complete_second_order"] for r in rows)==35
    assert max(abs(r["tighter_quadrature_over_default_minus_one"]) for r in rows)<1e-10
    solar=next(r for r in rows if r["reaction"]=="c12p" and r["temp_k"]==1.5e7)
    high=next(r for r in rows if r["reaction"]=="o16p" and r["temp_k"]==4e7)
    # These regression controls show source differences and numerical window
    # sensitivity; do not encode them as accepted production physical errors.
    assert .24<solar["candidate_over_control_minus_one"]<.27
    assert abs(high["cutoff_60kev_over_100_minus_one"])>.4
    capture=report["electron_capture_controls"]
    assert len(capture)==16
    for row in capture:
        assert 10<row["temp_mk"]<16
        assert row["screening_ratio"]<1
        assert abs(row["reaclib_pep_over_cf88_minus_one"])<.001
        assert row["bare_over_eq20_minus_one"]>.2
