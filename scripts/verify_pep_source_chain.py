"""Audit historical versus printed pep/pp normalization; never route rates."""
import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.special import roots_laguerre
from scipy.constants import physical_constants
from stel_evo.hydrogen import Abundances, REACTIONS, Q_MEV, NU_MEV, coefficients, evaluate
from verify_physical_rate_sources import (
    MESA_COMMIT, MESA_TEST_SHA256, MESA_MAPPING, parse_mesa_raw,
    sfiii_pep_per_rho_ye, cf88_pp_pep,
)


# Numerical evidence from Bahcall & May 1969 Table 1, inspected in source.
TABLE = ((5.,1.),(4.,1.001),(3.,1.002),(2.,1.01),(1.5,1.03),
         (1.3,1.05),(1.1,1.07),(1.,1.09),(.9,1.11),(.8,1.15),
         (.7,1.19),(.6,1.26),(.5,1.35),(.4,1.50),(.3,1.77),(.2,2.33))
RAD_RATIO = 1.042 / 1.016  # rounded SFII reported correction factors only
K = physical_constants["Boltzmann constant"][0]*1e7
MU = physical_constants["atomic mass constant"][0]*1e3
ME = physical_constants["electron mass"][0]*1e3
H = physical_constants["Planck constant"][0]*1e7
E = physical_constants["elementary charge"][0]*physical_constants["speed of light in vacuum"][0]*10


def historical_integral(beta, *, order=None):
    """Original Eq29b; independent adaptive and Gauss-Laguerre quadrature."""
    beta = float(beta)
    if not math.isfinite(beta) or not .2 <= beta <= 5:
        raise ValueError("historical Table 1 comparison restricted to .2 <= beta <= 5")
    if order is None:
        return quad(lambda x: math.exp(-x)/-math.expm1(-2.5*beta/math.sqrt(x)),
                    0, math.inf, epsabs=1e-13, epsrel=1e-13)[0]
    x, w = roots_laguerre(order)
    return float(np.sum(w/-np.expm1(-2.5*beta/np.sqrt(x))))


def historical_ratio(t6, *, approximate=False):
    """Eq30 or Eq32 converted using fully ionized H/He, 1+X = 2 Ye."""
    if not math.isfinite(t6) or not 10 <= t6 <= 16:
        raise ValueError("historical solar approximation comparison requires 10 <= T6 <= 16")
    if approximate:
        return 1.102e-4/math.sqrt(t6)*(1+.02*t6)
    return 1.07e-4/math.sqrt(t6)*historical_integral(2/math.sqrt(t6))


def classical_screening(t6, rho, xh):
    """Explicit fully ionized H/He Debye diagnostic, not a validated model."""
    if not all(math.isfinite(v) for v in (t6,rho,xh)) or not (10<=t6<=16 and 1<=rho<=200 and 0<xh<1):
        raise ValueError("outside manufactured hot H/He screening audit domain")
    t=t6*1e6
    a=Abundances.from_mass_fractions({"p":xh,"he4":1-xh})
    ye=(1+xh)/2
    # Independently derive Debye length with SI definitions converted to cgs.
    ne=rho/MU*ye
    ion_z2_density=rho/MU  # pure H/He both Z^2/A=1
    ld=math.sqrt(K*t/(4*math.pi*E*E*(ne+ion_z2_density)))
    le=H/math.sqrt(2*math.pi*ME*K*t)
    exponent=E*E/(K*t*ld)
    bare=evaluate(rho,t,a,screening="none")
    screened=evaluate(rho,t,a,screening="weak_debye")
    pp,pep=(REACTIONS.index(x) for x in ("pp","pep"))
    normalized=lambda s:float(s.flux[pep]/s.flux[pp])/(rho*ye)
    return dict(temp_mk=t6,rho_cgs=rho,h_mass=xh,ye=ye,
                frozen_bare=normalized(bare),frozen_screened=normalized(screened),
                classical_screen_ratio=math.exp(-2*exponent),
                frozen_screen_ratio=normalized(screened)/normalized(bare),
                electron_thermal_wavelength_over_debye=le/ld,
                electron_classical_occupancy_indicator=ne*le**3/2,
                classical_pair_exponent=exponent)


def controls(t6, rho, xh):
    if not 10<t6<16:
        raise ValueError("strict overlap of source recommendations")
    out=classical_screening(t6,rho,xh)
    bare=out["frozen_bare"]
    q=historical_ratio(t6)
    approx=historical_ratio(t6,approximate=True)
    s3=sfiii_pep_per_rho_ye(t6)
    oldpp,oldpep=cf88_pp_pep(t6)
    return dict(**out,historical_eq30=q,historical_eq32=approx,
                historical_eq32_over_eq30_minus_one=approx/q-1,
                reconstructed_historical_times_rounded_radiative=approx*RAD_RATIO,
                printed_sfiii_eq20=s3,
                reconstructed_over_printed_minus_one=approx*RAD_RATIO/s3-1,
                frozen_bare_over_reconstructed_minus_one=bare/(approx*RAD_RATIO)-1,
                frozen_bare_over_printed_minus_one=bare/s3-1,
                historical_cf88_bare=oldpep/oldpp)


def energy_convention():
    """Solar spectrum-averaged energies, not local temperature-dependent spectra."""
    source={"pp":.2668,"pep":1.445,"hep":9.628,"be7ec":.814,
            "b8decay":6.735,"n13decay":.706,"o15decay":.996}
    rows=[]
    for name,value in source.items():
        j=REACTIONS.index(name)
        rows.append(dict(reaction=name,source_solar_mean_mev=value,
                         frozen_solar_mean_mev=float(NU_MEV[j]),
                         frozen_minus_printed_mev=float(NU_MEV[j]-value),
                         frozen_atomic_mass_q_mev=float(Q_MEV[j]),
                         frozen_heat_mev=float(Q_MEV[j]-NU_MEV[j])))
    chains=[]
    for pep_count in (0,1,2):
        weights={"pp":2-pep_count,"pep":pep_count,"pd":2,"he3he3":1}
        gross=sum(n*Q_MEV[REACTIONS.index(r)] for r,n in weights.items())
        nu=sum(n*NU_MEV[REACTIONS.index(r)] for r,n in weights.items())
        chains.append(dict(pep_initiations=pep_count,gross_mev=float(gross),
                           neutrino_mev=float(nu),heat_mev=float(gross-nu)))
    return dict(source="https://doi.org/10.1103/PhysRevC.65.025801 Table I",
                source_averaging="solar temperature profile, electron and ion motion, atomic ionization",
                source_f17_not_listed=True,rows=rows,complete_ppi_chains=chains)


def report(mesa_path=None):
    result={"scope":"source inconsistency audit, not an evaluated replacement or physical acceptance",
            "sources":{"bahcall_may":"https://doi.org/10.1086/149886 Eq29b,30,32,Table1",
            "solar_fusion_i":"https://arxiv.org/abs/astro-ph/9805121 Eq19",
            "solar_fusion_ii":"https://arxiv.org/abs/1004.2318 manuscript Eq41,45,46",
            "solar_fusion_iii":"https://arxiv.org/html/2405.06470v2 Eq20",
            "radiative":"https://doi.org/10.1103/PhysRevC.67.035502; SFII rounded ratio reused",
            "screening":"https://doi.org/10.1093/mnras/stz904 Eq14–16"},
            "original_source_bytes_authenticated":False,"mesa_executable_run_here":False,
            "table1_radiative_free":[],
            "controls":[controls(t,r,x) for t in (10.1,12.,14.,15.9)
                        for r in (1.,10.,100.,200.) for x in (.36,.7)],
            "kushnir_solar_center_control":classical_screening(16.,150.,.36),
            "energy_convention":energy_convention(),
            "mesa_committed_raw":None}
    for beta,printed in TABLE:
        adaptive=historical_integral(beta)
        result["table1_radiative_free"].append(dict(beta=beta,source_printed=printed,
            adaptive=adaptive,laguerre64=historical_integral(beta,order=64),
            laguerre128=historical_integral(beta,order=128),
            adaptive_over_printed_minus_one=adaptive/printed-1))
    if mesa_path is not None:
        raw=Path(mesa_path).read_bytes()
        if hashlib.sha256(raw).hexdigest()!=MESA_TEST_SHA256:
            raise ValueError("pinned MESA raw source checksum mismatch")
        row=parse_mesa_raw(raw.decode("ascii"))[1e7]
        v=row[MESA_MAPPING["pep"]]/row[MESA_MAPPING["pp"]]
        rates=coefficients(1e7)
        frozen=rates[REACTIONS.index("pep")]/rates[REACTIONS.index("pp")]
        result["mesa_committed_raw"]={"commit":MESA_COMMIT,"sha256":MESA_TEST_SHA256,
            "temperature_mk":10.,"raw_ratio":v,"frozen_ratio":float(frozen),
            "raw_over_historical_eq30_minus_one":v/historical_ratio(10.)-1,
            "raw_over_reconstructed_minus_one":v/(historical_ratio(10.,approximate=True)*RAD_RATIO)-1,
            "printed_sfiii_eq20":None}
    return result


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--mesa-raw",type=Path)
    args=p.parse_args()
    print(json.dumps(report(args.mesa_raw),sort_keys=True,indent=2,allow_nan=False))
