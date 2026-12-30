"""Reproduce bounded manufactured hot-evolution cases from an installed package.

Examples: python path/to/scripts/verify_mass_evolution.py --mesh 2 4 8 --steps 1
          python path/to/scripts/verify_mass_evolution.py --mesh 4 --steps 1 2 4
No observational or matching-to-MESA claim.
"""
import argparse
import json
import math
import time
from pathlib import Path

import numpy as np
from stel_evo.hydrogen import Abundances, BurningError
from stel_evo.mass_structure import MassBoundary, solve_mass_structure
from stel_evo.microphysics import K_B_CGS,M_U_CGS,G_CGS,ConstantOpacity
from stel_evo.structure import Scales,StructureError
from stel_evo.evolution import initialize,advance
from verify_structure import independent_convective


def fixture():
    mix=Abundances.from_mass_fractions({"p":.7,"he4":.28,"c12":.003,"n14":.001,"o16":.016})
    rho0,T0=100.,15e6
    P0=K_B_CGS*T0*rho0/(M_U_CGS*mix.mu)
    r0=math.sqrt(2.5*P0/(4*math.pi*G_CGS*rho0**2))
    m0=4*math.pi*rho0*r0**3
    _,ref=independent_convective()
    theta=ref[-1,1]
    M=m0*ref[-1,0]
    return mix,MassBoundary(M,P0*theta**2.5,T0*theta),Scales(rho0,T0,10.),ConstantOpacity(1e4)


def run(shells,steps,points=201,tolerance=1e-5):
    started=time.monotonic()
    mix,boundary,scales,opacity=fixture()
    status="complete"
    ledgers=[]
    state=None
    error=None
    try:
        p=solve_mass_structure(boundary,scales,mix,opacity,lambda _:10.,
                               tolerance=tolerance,points=points)
        state=initialize(boundary,scales,mix,opacity,shells=shells,screening="none",
                         initial_profile=p,tolerance=tolerance,points=points)
        initial=state
        for _ in range(steps):
            state=advance(state,boundary,scales,opacity,1e12/steps,screening="none",
                          tolerance=tolerance,points=points)
            ledgers.append(state.energy)
    except (BurningError,StructureError,ValueError) as exc:
        status="rejected"
        error=str(exc)
    report={"shells":shells,"steps_requested":steps,"steps_accepted":len(ledgers),
            "points":points,"tolerance":tolerance,"status":status,"diagnostic":error,
            "seconds":time.monotonic()-started}
    if state is not None:
        gross=math.fsum(x.nuclear_erg for x in ledgers)
        err=math.fsum(x.unexplained_erg for x in ledgers)
        p=state.profile
        report.update({"age_s":state.age_s,"XH_center":state.central_hydrogen,
                       "XHe_center":float(state.shell_mass_fractions[0,3]),
                       "R_cm":p.radius_surface_cm,"L_erg_s":p.surface_luminosity,
                       "Tc_K":float(p.temperature_k[0]),"rho_c":float(p.density_cgs[0]),
                       "Teff_K":p.effective_temperature_k,
                       "R_fractional_change":p.radius_surface_cm/initial.profile.radius_surface_cm-1,
                       "cumulative_first_law_residual":abs(err)/max(abs(gross),1e-12),
                       "max_step_residual":max((x.relative_residual for x in ledgers),default=None),
                       "max_structure_residual":p.max_rms_residual})
    return report


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--mesh",type=int,nargs="+",default=[2,4,8])
    parser.add_argument("--steps",type=int,nargs="+",default=[1])
    parser.add_argument("--points",type=int,default=201)
    parser.add_argument("--tolerance",type=float,default=1e-5)
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    result={"scope":"manufactured hot truncated convective numerical control, not 1/3 Msun",
            "cases":[]}
    for n in args.mesh:
        for k in args.steps:
            case=run(n,k,args.points,args.tolerance)
            print(json.dumps(case),flush=True)
            result["cases"].append(case)
            args.output.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
