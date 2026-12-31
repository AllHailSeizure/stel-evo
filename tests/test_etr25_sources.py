"""Offline diagnostic controls, no external rate data in CI."""
from decimal import Decimal
import math

import numpy as np
import pytest

from stel_evo.hydrogen import coefficients,REACTIONS
from verify_etr25_sources import (
    NODES,authenticate,parse_pdf_layout,parse_pdf_raw,parse_author_output,
    independent_rate,reservoir_diagnostic,sensitivity,source_curve,validate_rows,
)


def synthetic_pdf_table():
    return ("Table 6. Total laboratory reaction rates for manufactured fixture.\n"
            +"\n".join(f"{T/1000:.3f} 1.000E-03 2.000E-03 3.000E-03 1.500E+00 "
            +"0.140 1.000E-01 2.000E-01 3.000E-01 1.500E+00" for T in NODES)
            +"\nN OTE— manufactured fixture\n")


def test_independent_source_extractors_and_fail_closed_rows(tmp_path):
    text=synthetic_pdf_table()
    rows=parse_pdf_layout(text,6)
    assert rows==parse_pdf_raw(text,6) and len(rows)==17
    assert rows[0]==(5,Decimal(".001"),Decimal(".002"),Decimal(".003"),Decimal("1.5"))
    with pytest.raises(ValueError,match="missing"):parse_pdf_layout(text,23)
    with pytest.raises(ValueError,match="missing"):parse_pdf_raw(text.replace("0.005 ","0.004 ",1),6)
    with pytest.raises(ValueError,match="invalid"):validate_rows([(r[0],r[3],r[2],r[1],r[4]) for r in rows])
    f=tmp_path/"synthetic.out"
    f.write_text("17O(p,a)14N\nCalculated with synthetic\nSamples = 50000\nT9 header\n"
        +"\n".join(f"{T/1000:.3f} 1.000E-03 2.000E-03 3.000E-03 1.500E+00" for T in NODES)+"\n\n")
    assert parse_author_output(f,"17O(p,a)14N")==rows
    with pytest.raises(ValueError,match="unexpected"):parse_author_output(f,"wrong")
    with pytest.raises(ValueError,match="SHA256"):authenticate(f,"0"*64)


def test_bare_rate_and_fixed_reservoir_controls():
    for T in (5,15,40):
        frozen=dict(zip(REACTIONS,coefficients(T*1e6)))
        for name in ("pd","he3he3","he3he4","o16p","o17pa"):
            assert independent_rate(name,T)==pytest.approx(frozen[name],rel=1e-12)
        q=reservoir_diagnostic(frozen)
        assert q["pp_balance_residual"]<1e-12
        assert q["independent_root_relative"]<1e-12
        assert 0<q["fraction_to_he3he4"]<1
        assert q["steady_o17_over_o16"]==pytest.approx(frozen["o16p"]/frozen["o17pa"])
        # Manufactured corner values, equal gamma and alpha medians.
        source={n:(T,Decimal(str(.5*frozen[n])),Decimal(str(frozen[n])),Decimal(str(2*frozen[n])),Decimal(2))
                for n in ("pd","he3he3","he3he4","o16p","o17pa")}
        source["o17pg"]=source["o17pa"]
        s=sensitivity(T,source)
        assert max(abs(v) for v in s["median_relative"].values())<1e-12
        assert s["conditional_omitted_gamma_branch"]==pytest.approx(dict(median=.5,corner_low=.2,corner_high=.8))
    rows=parse_pdf_layout(synthetic_pdf_table(),6)
    fit=source_curve(rows,2)
    assert math.exp(float(fit(-15.0**(-1/3))))==pytest.approx(.002)
    assert np.isnan(fit(-4.99**(-1/3)))
    assert np.isnan(fit(-40.01**(-1/3)))
