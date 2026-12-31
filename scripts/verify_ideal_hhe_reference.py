"""Hash-checked committed MESA EOS controls for the ideal H/He research model.

This does not execute MESA and does not predict stellar tracks.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path

from stel_evo.ionization_reference import evaluate_ideal_hhe

MESA_COMMIT="c8c202662922a22b3efefa824473ad615c623afd"
MESA_EOS_TEST_SHA256="fb6ed316e61b3da257cc3f2923317a82c9d413e902646051fa237d705be6769a"


def parse_mesa_eos(text):
    fields={"X","Y","Z","abar","zbar","logRho","logT","T6","P","E","S",
            "mu","lnfree_e","eta","grad_ad","chiRho","chiT","gamma1","gamma3"}
    records=[]
    row=None
    for line in text.splitlines():
        parts=line.split()
        if len(parts)!=2 or parts[0] not in fields:
            continue
        key,value=parts
        value=float(value.replace("D","E"))
        if key=="X":
            if row is not None:
                raise ValueError("incomplete upstream EOS row")
            row={}
        if row is None:
            continue
        if key in row and row[key]!=value:
            raise ValueError("inconsistent duplicate upstream EOS field")
        row[key]=value
        if set(row)==fields:
            records.append(row)
            row=None
            if len(records)==16:
                break
    if len(records)!=16:
        raise ValueError("expected 16 upstream EOS DT test states")
    return records


def compare_mesa_eos(path):
    raw=Path(path).read_bytes()
    if hashlib.sha256(raw).hexdigest()!=MESA_EOS_TEST_SHA256:
        raise ValueError("pinned MESA EOS test output checksum mismatch")
    comparison=[]
    for row in parse_mesa_eos(raw.decode("ascii")):
        rho=10**row["logRho"]
        temp=10**row["logT"]
        x,y,z=row["X"],row["Y"],row["Z"]
        entry=dict(x=x,y=y,z=z,rho_cgs=rho,temp_k=temp,mesa_committed=row)
        if z!=0:
            entry["status"]="rejected: metal composition unsupported"
        elif not 5e3<=temp<=4e7:
            entry["status"]="rejected: research temperature domain"
        else:
            s=evaluate_ideal_hhe(rho,temp,x,y,radiation=True,ionization_mode="equilibrium")
            full=evaluate_ideal_hhe(rho,temp,x,y,radiation=True,ionization_mode="fully_ionized")
            def results(model):
                mu=1/(x+y/4+model.electron_fraction)
                return dict(pressure_cgs=model.pressure_cgs,
                    pressure_relative=model.pressure_cgs/row["P"]-1,
                    internal_energy_erg_g=model.internal_energy_erg_g,
                    electron_fraction=model.electron_fraction,
                    electron_fraction_absolute=model.electron_fraction-math.exp(row["lnfree_e"]),
                    mu=mu,mu_relative=mu/row["mu"]-1,
                    gamma1_absolute=model.gamma1-row["gamma1"],
                    gamma3_absolute=model.gamma3_minus_one+1-row["gamma3"],
                    nabla_ad_absolute=model.nabla_ad-row["grad_ad"],
                    chi_rho_relative=model.chi_rho/row["chiRho"]-1,
                    chi_t_relative=model.chi_t/row["chiT"]-1,
                    eta=model.electron_eta,
                    charge_neutrality_relative=model.charge_neutrality_relative_residual)
            entry["status"]="diagnostic: different EOS physics; not matched"
            entry["equilibrium"]=results(s)
            entry["fixed_fully_ionized"]=results(full)
        comparison.append(entry)
    differences=[]
    # Fixed composition/density energy differences cancel a common additive
    # zero, unlike absolute E comparisons. MESA may also blend physics.
    for x in (0.,1.):
        low,high=[next(r for r in comparison if r["x"]==x and r["z"]==0 and
                       math.isclose(r["temp_k"],t)) for t in (1e4,1e5)]
        delta_mesa=high["mesa_committed"]["E"]-low["mesa_committed"]["E"]
        delta_local=high["equilibrium"]["internal_energy_erg_g"]-low["equilibrium"]["internal_energy_erg_g"]
        differences.append(dict(x=x,rho_cgs=.1,temp_low_k=1e4,temp_high_k=1e5,
                               delta_mesa_erg_g=delta_mesa,delta_local_erg_g=delta_local,
                               local_over_mesa_minus_one=delta_local/delta_mesa-1))
    return dict(scope="fixed H1/He4 ideal ground-state research controls; no MESA run",
                mesa_commit=MESA_COMMIT,mesa_test_sha256=MESA_EOS_TEST_SHA256,
                local_mesa_executable_run=False,absolute_energy_zero_matched=False,
                comparison=comparison,same_density_temperature_energy_differences=differences)


def thermodynamic_grid():
    """Finite-difference research grid; record all strict rejects."""
    out=[]
    h=2e-5
    for x in (0.,.7,1.):
        for rho in (1e-6,.01,.1,10.,199.):
            for t in (1e4,1e5,1e6,15e6,39e6):
                for mode in ("equilibrium","fully_ionized"):
                    row=dict(x=x,y=1-x,rho_cgs=rho,temp_k=t,mode=mode)
                    def m(r,T):
                        return evaluate_ideal_hhe(r,T,x,1-x,radiation=True,ionization_mode=mode)
                    try:
                        s=m(rho,t)
                    except ValueError as e:
                        row.update(status="rejected",diagnostic=str(e))
                        out.append(row)
                        continue
                    row.update(status="accepted",
                               charge_neutrality_relative=s.charge_neutrality_relative_residual,
                               ye=s.electron_fraction,eta=s.electron_eta,
                               ion_classical_fugacity=s.ion_classical_fugacity_max)
                    try:
                        a,b,c,d=(m(rho*math.exp(h),t),m(rho*math.exp(-h),t),
                                 m(rho,t*math.exp(h)),m(rho,t*math.exp(-h)))
                    except ValueError as e:
                        row.update(status="derivative stencil rejected",diagnostic=str(e))
                        out.append(row)
                        continue
                    p=s.pressure_cgs
                    row.update(
                        chi_rho_relative=abs(math.log(a.pressure_cgs/b.pressure_cgs)/(2*h*s.chi_rho)-1),
                        chi_rho_absolute=abs(math.log(a.pressure_cgs/b.pressure_cgs)/(2*h)-s.chi_rho),
                        chi_t_relative=abs(math.log(c.pressure_cgs/d.pressure_cgs)/(2*h*s.chi_t)-1),
                        cv_relative=abs((c.internal_energy_erg_g-d.internal_energy_erg_g)/(2*h*t*s.cv_erg_g_k)-1),
                        helmholtz_pressure_relative=abs(rho*(a.helmholtz_erg_g-b.helmholtz_erg_g)/(2*h*p)-1),
                        helmholtz_entropy_relative=abs(-(c.helmholtz_erg_g-d.helmholtz_erg_g)/(2*h*t*s.entropy_erg_g_k)-1),
                        maxwell_scaled=abs((a.internal_energy_erg_g-b.internal_energy_erg_g)/(2*h)
                                           -p*(1-s.chi_t)/rho)/(p/rho))
                    out.append(row)
    return out


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("mesa_test_output",type=Path)
    ap.add_argument("--output",type=Path,required=True)
    ap.add_argument("--grid",action="store_true",help="include 150-state thermodynamic derivative audit")
    args=ap.parse_args()
    report=compare_mesa_eos(args.mesa_test_output)
    if args.grid:
        report["thermodynamic_grid"]=thermodynamic_grid()
    args.output.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    print(f'{len(report["comparison"])} upstream rows; '
          f'{sum("equilibrium" in r for r in report["comparison"])} compared, '
          'remaining states explicitly rejected')
