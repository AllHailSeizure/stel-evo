"""Offline arithmetic and strict sample-count controls."""
import pytest

import verify_ratesmc_oxygen_source as control


def test_family_predictive_ranks_frozen():
    assert control.rank_limits(.16)==(270,388)
    assert control.rank_limits(.5)==(944,1104)
    assert control.rank_limits(.84)==(1660,1778)
    assert control.ALPHA==pytest.approx(.05/102)


def test_sample_reader_fails_closed(tmp_path,monkeypatch):
    monkeypatch.setattr(control,"N",3)
    monkeypatch.setattr(control,"TEMPS",(5,10))
    p=tmp_path/"sample.txt"
    p.write_text("T9 = 0.005\nSamples = 3\n1e-10\n2e-10\n3e-10\n\nT9 = 0.01\nSamples = 3\n3e-9\n2e-9\n1e-9\n\n")
    out=control.samples(p)
    assert list(out)==[5,10]
    assert list(out[10])==[1e-9,2e-9,3e-9]
    exact=p.read_text()
    p.write_text(exact.replace("T9 = 0.005","T9 = 0.0059"))
    with pytest.raises(ValueError,match="exact required published node"):control.samples(p)
    p.write_text(exact.replace("1e-9","nan"))
    with pytest.raises(ValueError,match="invalid source sample"):control.samples(p)
