"""Offline arithmetic controls; synthetic sources are not scientific evidence."""
from hashlib import sha256
import math

import numpy as np
import pytest

import verify_cno_alternate as control


def synthetic_source(tmp_path,monkeypatch):
    # Deliberately exact affine logged rates in source coordinates.
    lines=[]
    for n,p in (("f18","o18"),("ne19","f19")):
        lines.extend([f"{n} {p} by positron emission and electron capture; OHMT",
                    "T9 0.01 0.1"])
        for label,offset in (("lbeta+",-4.),("leps-",-6.),("lnu",-5.)):
            lines.append(f"lYeRho {label} diagnostic; {n} {p}")
            for i in range(1,12):
                lines.append(f"{i} {offset+i*.1+.01:.9f} {offset+i*.1+.1:.9f}")
        lines.append("")
    raw=("\n".join(lines)+"\n").encode()
    monkeypatch.setattr(control,"WEAK_SHA",sha256(raw).hexdigest())
    monkeypatch.setattr(control,"WEAK_BLOB",control.git_digest(raw))
    p=tmp_path/"weak.tables";p.write_bytes(raw)
    return control.WeakSource(p)


def test_independent_weak_source_interpolation_and_rejects(tmp_path,monkeypatch):
    weak=synthetic_source(tmp_path,monkeypatch)
    a=weak.value("f18",20.,10**1.5)
    assert a==pytest.approx(tuple(10**(v+.15+.02) for v in (-4.,-6.,-5.)),rel=1e-12)
    assert a==pytest.approx(weak.decimal("f18",20.,10**1.5),rel=1e-12)
    assert weak.controls()<1e-12
    with pytest.raises(ValueError):weak.value("f18",5.,100.)
    with pytest.raises(ValueError):weak.value("f18",20.,1.)
    with pytest.raises(ValueError):weak.value("f18",20.,math.nan)


def test_independent_rhs_counts_nuclear_charge_and_weak_capture(tmp_path,monkeypatch):
    w=synthetic_source(tmp_path,monkeypatch)
    y=control.Y0.copy()
    y[control.NAMES.index("f18")]=1e-6
    st=np.zeros(len(y),dtype=int)
    st[control.NAMES.index("f18")]=-1
    st[control.NAMES.index("o18")]=1
    g=[dict(name="f18weak",left=("f18",),right=("o18",),weak="table",nu=0.,rate=None,q=1.,st=st)]
    a,nu,split=control.flux_vector(g,y,20.,100.,w)
    dy,b,nu2,split2=control.independent_rhs(g,y,20.,100.,w)
    assert np.array_equal(a,b)
    assert np.array_equal(dy,st*a[0])
    assert nu==pytest.approx(nu2)
    assert split==pytest.approx(split2)
    assert np.sum(split)==pytest.approx(a[0])
    assert control.A@dy==0
    assert control.Z@dy==pytest.approx(-a[0])
    assert np.dot(control.A,control.Y0)==pytest.approx(1.)
    assert np.dot(control.A,control.Y_PRE)==pytest.approx(1.)
