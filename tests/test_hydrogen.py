import math
from decimal import Decimal, localcontext
from importlib.resources import files
import json

import numpy as np
import pytest
from scipy.integrate import solve_ivp

from stel_evo.hydrogen import (A, Z, SPECIES, REACTIONS, Abundances, BurningError,
                               coefficients, evaluate, burn, mix_shells, remap_shells)

SOURCE = json.loads(files("stel_evo").joinpath("hydrogen_rates.json").read_text(encoding="utf-8"))
MIXED = {"p":.70, "he4":.28, "c12":.003, "n14":.001, "o16":.016}
BASES = [MIXED, {"he4":.98,"c12":.02}, {"p":.70,"he4":.30},
         {**{n:1e-8 for n in SPECIES if n not in MIXED},
          **{**MIXED,"p":.70-(len(SPECIES)-len(MIXED))*1e-8}}]
MOLAR_ENERGY = 1.602176634e-6 * 6.02214076e23


def ref_rate(row, temperature):
    """High precision independent expansion of published Reaclib equation."""
    with localcontext() as ctx:
        ctx.prec=50
        t=Decimal(str(temperature))/Decimal(10**9)
        root=(t.ln()/3).exp()
        total=Decimal(0)
        for rs in row["sets"]:
            a,b,c,d,e,f,g=[Decimal(str(x)) for x in rs["a"]]
            total+=(a+b/t+c/root+d*root+e*t+f*root**5+g*t.ln()).exp()
        return float(total)


def ref_rhs(t, rho, y, rates=None):
    """Independent graph application; loops and Counter-free multiplicities."""
    rates = rates if rates is not None else [ref_rate(r,t) for r in SOURCE["reactions"]]
    rhs=np.zeros(len(y))
    flux=[]
    gross=nu=0.
    for rate,r in zip(rates,SOURCE["reactions"]):
        rs=r["reactants"]
        f=rate*rho**(len(rs)-1)
        if r["weak"]=="capture":
            f*=rho*sum(z*v for z,v in zip(Z,y))
        for n in rs:
            f*=y[SPECIES.index(n)]
        for n in set(rs):
            f/=math.factorial(rs.count(n))
        flux.append(f)
        for n in rs:
            rhs[SPECIES.index(n)]-=f
        for n in r["products"]:
            rhs[SPECIES.index(n)]+=f
        # Compute Q independently from the tabulated atomic mass excess.
        m={v["name"]:v["atomic_mass_excess_mev"] for v in SOURCE["isotopes"]}
        q=(sum(m[n] for n in rs)-sum(m[n] for n in r["products"]))
        gross+=f*q*MOLAR_ENERGY
        nu+=f*r["neutrino_mev"]*MOLAR_ENERGY
    return np.asarray(flux), rhs, gross,nu


def test_source_graph_and_cycle_q():
    assert len(REACTIONS)==20
    assert SOURCE["rate_sha256"]=="24e1f37c502cf8521109b7dd91cb73d2d4acf38f94ffd1fe1fb1e4beec3ba862"
    for r in SOURCE["reactions"]:
        ia=[SPECIES.index(n) for n in r["reactants"]]
        ib=[SPECIES.index(n) for n in r["products"]]
        assert sum(A[ia])==sum(A[ib])
        # Charge including final positron or initial electron.
        assert sum(Z[ia])-sum(Z[ib]) == (0 if r["weak"]=="none" else 1)
        assert all(abs(r["q_mev"]-q)<.002 for q in r["reaclib_q_mev"])
    q={r["id"]:r["q_mev"] for r in SOURCE["reactions"]}
    pp1=2*q["pp"]+2*q["pd"]+q["he3he3"]
    cno=sum(q[n] for n in ("c12p","n13decay","c13p","n14p","o15decay","n15pa"))
    assert pp1==pytest.approx(26.730968386,abs=2e-9)
    assert cno==pytest.approx(pp1,abs=1e-10)


@pytest.mark.parametrize("t",[5e6,1.5e7,2.5e7,4e7])
def test_rate_and_rhs_reference(t):
    rates=np.array([ref_rate(r,t) for r in SOURCE["reactions"]])
    np.testing.assert_allclose(coefficients(t),rates,rtol=1e-6,atol=1e-300)
    for rho in (1.,100.,200.):
        for mix in BASES:
            a=Abundances.from_mass_fractions(mix)
            f,dy,q,nu=ref_rhs(t,rho,a.Y,rates)
            actual=evaluate(rho,t,a,screening="none")
            np.testing.assert_allclose(actual.flux,f,rtol=1e-5,atol=1e-40)
            np.testing.assert_allclose(actual.dydt,dy,rtol=1e-5,atol=1e-40)
            assert abs(A@actual.dydt)<=1e-12*max(np.max(actual.flux),1e-40)
            np.testing.assert_allclose([actual.gross_erg_g_s,actual.reaction_neutrino_erg_g_s,actual.heat_erg_g_s],
                                       [q,nu,q-nu],rtol=1e-5,atol=1e-20)
            assert actual.pp_heat_erg_g_s+actual.cno_heat_erg_g_s==pytest.approx(actual.heat_erg_g_s,abs=1e-20)
    assert evaluate(100,t,Abundances.from_mass_fractions(BASES[2]),screening="none").cno_heat_erg_g_s==0
    assert np.all(evaluate(100,t,Abundances.from_mass_fractions(BASES[1]),screening="none").flux==0)


def test_domain_and_weak_scaling():
    a=Abundances.from_mass_fractions({"p":.70,"he4":.30})
    f1=evaluate(1,15e6,a,screening="none").flux
    f2=evaluate(2,15e6,a,screening="none").flux
    assert f2[0]/f1[0]==pytest.approx(2)
    assert f2[1]/f1[1]==pytest.approx(4)
    assert evaluate(1,15e6,a,screening="weak_debye").flux[0]>f1[0]
    with pytest.raises(ValueError):
        evaluate(1,4e6,a,screening="none")
    with pytest.raises(ValueError):
        evaluate(float("nan"),15e6,a,screening="none")
    with pytest.raises(ValueError):
        Abundances.from_mass_fractions({"p":1,"c13":-.01})
    with pytest.raises(ValueError):
        evaluate(10,15e6,a,screening="unknown")
    dense=Abundances.from_mass_fractions({"p":.7,"c12":.3})
    with pytest.raises(BurningError):
        evaluate(200,5e6,dense,screening="weak_debye")


def test_beta_decay_and_identical_collision():
    x=Abundances.from_mass_fractions({"n13":1.})
    k=coefficients(15e6)[REACTIONS.index("n13decay")]
    # Pure one-body beta decay, exact analytic abundance and ledger.
    time=1/k
    b=burn(100,15e6,x,time,screening="none")
    assert b.abundances.X[SPECIES.index("n13")]==pytest.approx(math.exp(-1),rel=1e-6)
    assert b.abundances.X[SPECIES.index("c13")]==pytest.approx(1-math.exp(-1),rel=1e-6)
    assert b.reaction_extent[REACTIONS.index("n13decay")]==pytest.approx((1-math.exp(-1))/13,rel=1e-6)
    # pp collision identical p includes 1/2!; no CNO without catalysts.
    x=Abundances.from_mass_fractions({"p":1.})
    f=evaluate(100,15e6,x,screening="none").flux
    assert f[0]==pytest.approx(50*coefficients(15e6)[0],rel=1e-10)


@pytest.mark.parametrize("t",[10e6,15e6,30e6])
def test_independent_stiff_trajectory(t):
    a=Abundances.from_mass_fractions(MIXED)
    duration=1e13
    rates=[ref_rate(r,t) for r in SOURCE["reactions"]]
    # Separate equations integrate isotopes and gross/nu energy in molar MeV,
    # not the production step's integrated reaction extents.
    def rhs(_,s):
        f,dy,q,nu=ref_rhs(t,100,s[:len(A)],rates)
        by_group={"pp":0.,"cno":0.}
        masses={i["name"]:i["atomic_mass_excess_mev"] for i in SOURCE["isotopes"]}
        for reaction,flux in zip(SOURCE["reactions"],f):
            q_local=sum(masses[n] for n in reaction["reactants"])-sum(masses[n] for n in reaction["products"])
            by_group[reaction["group"]]+=flux*(q_local-reaction["neutrino_mev"])
        return np.r_[dy,q/MOLAR_ENERGY,nu/MOLAR_ENERGY,by_group["pp"],by_group["cno"]]
    oracle=solve_ivp(rhs,(0,duration),np.r_[a.Y,0.,0.,0.,0.],method="Radau",rtol=2e-11,atol=1e-24)
    assert oracle.success
    b=burn(100,t,a,duration,screening="none")
    np.testing.assert_allclose(b.abundances.Y,oracle.y[:len(A),-1],rtol=1e-4,atol=1e-16)
    assert b.gross_erg_g==pytest.approx(oracle.y[-4,-1]*MOLAR_ENERGY,rel=1e-4)
    assert b.reaction_neutrino_erg_g==pytest.approx(oracle.y[-3,-1]*MOLAR_ENERGY,rel=1e-4)
    assert b.pp_heat_erg_g==pytest.approx(oracle.y[-2,-1]*MOLAR_ENERGY,rel=1e-4)
    assert b.cno_heat_erg_g==pytest.approx(oracle.y[-1,-1]*MOLAR_ENERGY,rel=1e-4)
    assert b.max_baryon_drift<=1e-10
    assert b.energy_residual<=1e-5
    assert b.abundances.X[0]<a.X[0]
    assert b.abundances.X[SPECIES.index("he4")]>a.X[SPECIES.index("he4")]
    assert a.X[0]==.70
    for tol in (1e-9,1e-10):
        fine=burn(100,t,a,duration,screening="none",rtol=tol)
        np.testing.assert_allclose(fine.abundances.Y,oracle.y[:len(A),-1],rtol=1e-4,atol=1e-16)
    half=burn(100,t,a,duration/2,screening="none")
    resumed=burn(100,t,half.abundances,duration/2,screening="none")
    np.testing.assert_allclose(resumed.abundances.Y,b.abundances.Y,rtol=1e-4,atol=1e-16)


def test_shell_mixing_remap_and_rejected_state():
    xs=np.array([Abundances.from_mass_fractions({"p":p,"he4":1-p}).X for p in [.4,.5,.7,.8]])
    edges=np.array([0.,1.,4.,6.,10.])
    mixed=mix_shells(edges,xs,[True,True,False,True])
    assert np.all(mixed[:2,0]==.475)
    assert np.array_equal(mixed[2:],xs[2:])
    np.testing.assert_allclose(np.diff(edges)@mixed,np.diff(edges)@xs,rtol=1e-12,atol=0)
    new=np.array([0.,2.,3.,8.,10.])
    remap=remap_shells(edges,mixed,new)
    np.testing.assert_allclose(np.diff(new)@remap,np.diff(edges)@xs,rtol=1e-12,atol=0)
    x=Abundances(tuple(xs[0]))
    with pytest.raises(ValueError):
        burn(1,15e6,x,-1,screening="none")
    assert x.X==tuple(xs[0])


def test_screened_burn_does_not_activate_unreachable_catalysts():
    a=Abundances.from_mass_fractions({"p":.7,"he4":.3})
    local=evaluate(100,15e6,a,screening="weak_debye")
    assert local.cno_heat_erg_g_s==0
    for method in ("BDF","Radau"):
        b=burn(100,15e6,a,1e11,screening="weak_debye",method=method)
        assert b.abundances.X[0]<.7
        assert b.cno_heat_erg_g==0
        assert all(b.abundances.X[SPECIES.index(n)]==0 for n in ("c12","n14","o16"))


def test_pp_and_cno_dominance_and_non_equilibrium():
    mix=Abundances.from_mass_fractions(MIXED)
    low=burn(100,10e6,mix,1e13,screening="none")
    high=burn(100,30e6,mix,1e13,screening="none")
    assert low.pp_heat_erg_g>100*low.cno_heat_erg_g
    assert high.cno_heat_erg_g>100*high.pp_heat_erg_g
    # The originally absent He3 is still produced, not imposed at equilibrium.
    assert low.abundances.X[SPECIES.index("he3")]>0
    assert evaluate(100,10e6,low.abundances,screening="none").dydt[SPECIES.index("he3")]>0.


def test_stiff_reject_retry_does_not_advance_on_invalid_step(monkeypatch):
    from types import SimpleNamespace
    from stel_evo import hydrogen as module
    original=module.solve_ivp
    calls=[]
    def first_bad(*args,**kw):
        calls.append(1)
        if len(calls)==1:
            y0=args[2].copy()
            y0[0]=-1e-8
            return SimpleNamespace(y=y0[:,None],success=True,t=[args[1][-1]])
        return original(*args,**kw)
    monkeypatch.setattr(module,"solve_ivp",first_bad)
    a=Abundances.from_mass_fractions({"p":.7,"he4":.3})
    b=burn(100,15e6,a,1e11,screening="none")
    assert b.attempts==2 and b.duration_s==1e11 and a.X[0]==.7
    def all_bad(*args,**kwargs):
        bad=args[2].copy(); bad[0]=-1e-8
        return SimpleNamespace(y=bad[:,None],success=True,t=[args[1][-1]])
    monkeypatch.setattr(module,"solve_ivp",all_bad)
    with pytest.raises(BurningError):
        burn(100,15e6,a,1e11,screening="none",max_retries=1)
    assert a.X[0]==.7



def test_two_body_conservation_limited_analytic_fixture(monkeypatch):
    from stel_evo import hydrogen as module
    # Manufactured single pp reaction: demonstrate the identical-particle
    # factor in an integrated analytic two-body test, not a physical pp rate.
    k=1e-12
    rates=np.zeros(len(REACTIONS))
    rates[REACTIONS.index("pp")]=k
    monkeypatch.setattr(module,"coefficients",lambda _:rates)
    a=Abundances.from_mass_fractions({"p":1.})
    b=burn(100,15e6,a,1e10,screening="none")
    expected=1/(1+100*k*1e10)
    assert b.abundances.Y[0]==pytest.approx(expected,rel=1e-6)
    assert b.abundances.Y[1]==pytest.approx((1-expected)/2,rel=1e-6)
    assert b.max_baryon_drift<=1e-10
    assert b.energy_residual<=1e-5


def test_moving_convective_boundary_conserves_trace_inventory():
    edges=np.array([0.,1.,3.,6.,10.])
    x=np.array([Abundances.from_mass_fractions({"p":p,"he4":1-p-tr,"c12":tr}).X
                for p,tr in [(.4,1e-12),(.5,2e-12),(.6,0.),(.7,3e-12)]])
    initial=np.diff(edges)@x
    first=mix_shells(edges,x,[True,True,False,False])
    second=mix_shells(edges,first,[False,True,True,False])
    assert np.array_equal(second[0],first[0])
    assert np.array_equal(second[3],first[3])
    np.testing.assert_allclose(np.diff(edges)@second,initial,rtol=1e-12,atol=0)
    new=np.array([0.,2.,5.,7.,10.])
    mapped=remap_shells(edges,second,new)
    np.testing.assert_allclose(np.diff(new)@mapped,initial,rtol=1e-12,atol=0)


def test_classical_weak_screening_pep_suppression():
    # Independent SI Debye-radius derivation, including both electrons and ions.
    # The pp pair charge is +1; pep includes an initial electron, giving -1.
    mix=Abundances.from_mass_fractions({"p":.70,"he4":.30})
    rho,T=100.,15e6
    eps0=8.8541878128e-12
    e=1.602176634e-19
    k=1.380649e-23
    mu=1.66053906660e-27
    n_H=rho*1000*.7/mu
    n_He=rho*1000*.3/(4*mu)
    n_e=n_H+2*n_He
    debye=math.sqrt(eps0*k*T/(e*e*(n_H+4*n_He+n_e)))
    exponent=e*e/(4*math.pi*eps0*debye*k*T)
    bare=evaluate(rho,T,mix,screening="none")
    screened=evaluate(rho,T,mix,screening="weak_debye")
    assert screened.flux[REACTIONS.index("pp")]/bare.flux[REACTIONS.index("pp")]==pytest.approx(math.exp(exponent),rel=1e-8)
    assert screened.flux[REACTIONS.index("pep")]/bare.flux[REACTIONS.index("pep")]==pytest.approx(math.exp(-exponent),rel=1e-8)
    assert screened.flux[REACTIONS.index("pep")]<bare.flux[REACTIONS.index("pep")]
