"""Offline parser, interpolation, and reaction coupling with synthetic grid.

Real published grid is verified separately by scripts/verify_be7_capture.py.
"""
import hashlib
import math

import numpy as np
import pytest

from stel_evo import be7_capture
from stel_evo.hydrogen import Abundances, evaluate, burn, REACTIONS, SPECIES, NU_MEV, MEV_PER_MOL


def synthetic_file(tmp_path, monkeypatch, *, constant=False):
    # A complete manufactured log-linear grid with a frozen test digest.
    # No external rate values copied into the test suite.
    values=[]
    data=["# Synthetic control only",be7_capture._HEADER," \t[-]\t[K]\t[s-1]","--------\t----\t----\t-------"]
    for i in range(40,91):
        for j in range(-41,31):
            t,d=i/10,j/10
            r=-7 if constant else -8+.4*d-.2*(t-7)
            values.append(f"{d:.1f}\t{t:.1f}\t{r:.3f}\n")
            data.append(f"{len(values)}\t{d:.1f}\t{t:.1f}\t{r:.3f}")
    digest=hashlib.sha256("".join(values).encode("ascii")).hexdigest()
    monkeypatch.setattr(be7_capture,"TABLE_SHA256",digest)
    path=tmp_path/"synthetic.tsv"
    path.write_text("\n".join(data)+"\n",encoding="utf-8")
    return path,digest


def test_verified_parser_interpolation_and_faults(tmp_path,monkeypatch):
    p,digest=synthetic_file(tmp_path,monkeypatch)
    table=be7_capture.Be7CaptureTable(p)
    assert table.sha256==digest
    with monkeypatch.context() as patch:
        patch.setattr(be7_capture,"TABLE_SHA256","0"*64)
        assert table.sha256==digest
    for d,t in [(-4.1,4),(3,9),(1.535,7.124),(-2.31,5.56)]:
        assert table.rate(10**d,10**t)==pytest.approx(10**(-8+.4*d-.2*(t-7)),rel=1e-13)
    for d,t in [(10**-4.2,1e7),(1001,1e7),(1,1e3),(1,1.001e9),(0,1e6),(float("nan"),1e6)]:
        with pytest.raises(ValueError):
            table.rate(d,t)
    with pytest.raises(ValueError):
        table._values.setflags(write=True)
    text=p.read_text()
    # Guaranteed fault: change the first data row's final value.
    rows=text.splitlines()
    first=rows[4].split("\t")
    first[-1]=f"{float(first[-1])+.001:.3f}"
    rows[4]="\t".join(first)
    p.write_text("\n".join(rows)+"\n")
    with pytest.raises(ValueError,match="checksum"):
        be7_capture.Be7CaptureTable(p)
    p.write_text(text+text.splitlines()[-1]+"\n")
    with pytest.raises(ValueError,match="duplicate"):
        be7_capture.Be7CaptureTable(p)
    p.write_text("\n".join(text.splitlines()[:-1])+"\n")
    with pytest.raises(ValueError,match="incomplete"):
        be7_capture.Be7CaptureTable(p)


def test_explicit_capture_no_double_density_or_screen(tmp_path,monkeypatch):
    p,digest=synthetic_file(tmp_path,monkeypatch,constant=True)
    table=be7_capture.Be7CaptureTable(p)
    a=Abundances.from_mass_fractions({"be7":1.})
    i=REACTIONS.index("be7ec")
    for rho in (1.,20.,150.):
        for screen in ("none","weak_debye"):
            r=evaluate(rho,15e6,a,screening=screen,be7_capture=table)
            assert r.be7_capture_sha256==digest
            # Table probability already screened and density dependent; this
            # synthetic one is constant, therefore the flux is independent
            # of rho and external screening.
            assert r.flux[i]==pytest.approx(1e-7/7,rel=1e-13)
            assert r.reaction_neutrino_erg_g_s==pytest.approx(NU_MEV[i]*1e-7/7*MEV_PER_MOL,rel=1e-13)
    bare=evaluate(20.,15e6,a,screening="none")
    assert bare.be7_capture_sha256 is None
    assert bare.flux[i]!=pytest.approx(1e-7/7,rel=.01,abs=0)
    with pytest.raises(TypeError):
        evaluate(20.,15e6,a,screening="none",be7_capture="fake")
    with pytest.raises(ValueError):
        evaluate(20.,4e6,a,screening="none",be7_capture=table)
    b=burn(20.,15e6,a,1e7,screening="none",be7_capture=table)
    assert b.be7_capture_sha256==digest
    assert b.abundances.X[SPECIES.index("be7")]==pytest.approx(math.exp(-1),rel=2e-6)
    assert b.reaction_extent[i]==pytest.approx((1-math.exp(-1))/7,rel=2e-6)
    assert b.max_baryon_drift<=1e-10 and b.energy_residual<=1e-5

def test_evolution_checkpoint_binds_optional_source(tmp_path,monkeypatch):
    import json
    from stel_evo.mass_structure import solve_mass_structure
    from stel_evo.evolution import initialize, advance, make_checkpoint, restore_checkpoint
    from verify_mass_evolution import fixture
    p,digest=synthetic_file(tmp_path,monkeypatch,constant=True)
    table=be7_capture.Be7CaptureTable(p)
    mix,bound,scales,opacity=fixture()
    initial=solve_mass_structure(bound,scales,mix,opacity,lambda _:10.,
                                 tolerance=1e-5,points=201)
    state=initialize(bound,scales,mix,opacity,shells=2,screening="none",
                     initial_profile=initial,tolerance=1e-5,points=201,be7_capture=table)
    assert state.be7_capture_sha256==digest
    data=make_checkpoint(state,"synthetic-capture")
    missing=json.loads(data)
    del missing["state"]["be7_capture_sha256"]
    with pytest.raises(ValueError,match="Be7 source absent"):
        restore_checkpoint(json.dumps(missing),"synthetic-capture")
    state=restore_checkpoint(data,"synthetic-capture")
    with pytest.raises(ValueError,match="Be7 capture source"):
        advance(state,bound,scales,opacity,1e12,screening="none")
    new=advance(state,bound,scales,opacity,1e12,screening="none",
                tolerance=1e-5,points=201,be7_capture=table)
    assert new.be7_capture_sha256==digest and new.central_hydrogen<state.central_hydrogen
    assert new.energy.relative_residual<1e-5


def test_tabulated_capture_uses_spectator_electrons(tmp_path,monkeypatch):
    from stel_evo.hydrogen import SpectatorIsotope
    p,digest=synthetic_file(tmp_path,monkeypatch)
    table=be7_capture.Be7CaptureTable(p)
    ne=SpectatorIsotope("ne20",20,10,-7.041931310,.5,"MESA 26.4.1 isotope table")
    a=Abundances.from_mass_fractions({"be7":.5},spectators=(ne,))
    rho,t=10.,3e7
    # Independent electron count includes both elements, not an active-only
    # renormalization. The table already includes the density dependence.
    ye=4*.5/7+10*.5/20
    expected=10**(-8+.4*math.log10(rho*ye)-.2*(math.log10(t)-7))*.5/7
    r=evaluate(rho,t,a,screening="none",be7_capture=table)
    assert r.flux[REACTIONS.index("be7ec")]==pytest.approx(expected,rel=1e-13)
    assert r.be7_capture_sha256==digest
