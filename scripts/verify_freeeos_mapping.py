"""Frozen baryonic-to-elemental reference mapping and actual burn controls."""
import argparse
import json
import math
from pathlib import Path

from stel_evo.freeeos_mapping import (
    ATOMIC_MASS_U,CHARGES,FrozenFreeEosMixture,unsupported_inventory,
)
from stel_evo.hydrogen import A,SPECIES,Abundances,burn
from stel_evo.microphysics import K_B_CGS,M_U_CGS,C_CGS
from verify_freeeos_reference import ARCHIVE_SHA256,digest,evaluate,identity

MIXED={"p":.70,"he4":.28,"c12":.003,"n14":.001,"o16":.016}


def audit(archive,driver):
    if digest(archive)!=ARCHIVE_SHA256:
        raise ValueError("unexpected FreeEOS source archive")
    frozen=[]
    for label,mix in (
        ("existing_mixed_control",MIXED),
        ("pure_pp_initial",{"p":.7,"he4":.3}),
        ("isotopic_control",{"p":.6,"d":.1,"he3":.05,"he4":.23,"c12":.01,"c13":.01}),
        ("He_rich_control",{"he4":.98,"c12":.02}),
    ):
        a=Abundances.from_mass_fractions(mix)
        m=FrozenFreeEosMixture(a)
        for rho,t in ((100.,15e6),(1.,1e6),(1e-6,1e5)):
            ra=m.density_to_atomic_reference(rho)
            q=evaluate(driver,ra,t,m.eps)
            wrong=evaluate(driver,rho,t,m.eps)
            ub=m.specific_to_baryonic(q["energy"])
            cvb=m.specific_to_baryonic(q["cv"])
            dudrho_a=q["energy_dlogrho"]/ra
            dudrho_b=m.specific_density_derivative_to_baryonic(dudrho_a)
            ideal=rho*K_B_CGS*t/(M_U_CGS*a.mu)
            frozen.append(dict(label=label,isotopes=mix,rho_b=rho,T=t,
                mass_factor=m.atomic_mass_factor,rho_atomic=ra,eps=m.eps,
                electron_fraction_residual=abs(math.fsum(z*eps for z,eps in zip(CHARGES,m.eps))*
                                               m.atomic_mass_factor-a.electron_fraction),
                ion_electron_particle_residual=abs(math.fsum((z+1)*eps for z,eps in zip(CHARGES,m.eps))*
                                                     m.atomic_mass_factor-1/a.mu),
                gas=q,energy_per_baryonic_gram=ub,Cv_per_baryonic_gram=cvb,
                Maxwell_baryonic=abs(rho*rho*dudrho_b/q["pressure"]-(1-q["chi_t"])),
                reference_identity=identity(q,ra,t),
                wrong_density_pressure_relative=abs(wrong["pressure"]/q["pressure"]-1),
                ideal_pressure_relative=abs(q["pressure"]/ideal-1)))
    # Reuse the current tested manufactured fixed-T network trajectories.
    # These are actual integrations of the existing graph, not an evolving
    # star or accepted physical weak/screening rates.
    traces=[]
    for label,mix in (("existing_mixed_control",MIXED),("pure_pp_initial",{"p":.7,"he4":.3})):
        a=Abundances.from_mass_fractions(mix)
        for t in (10e6,15e6,30e6):
            b=burn(100.,t,a,1e13,screening="none")
            end=b.abundances
            missing=unsupported_inventory(end)
            try:
                FrozenFreeEosMixture(end)
                rejected=False
            except ValueError:
                rejected=True
            c_end=math.fsum(float(y*m) for y,m in zip(end.Y,ATOMIC_MASS_U))
            rest_loss=(FrozenFreeEosMixture(a).atomic_mass_factor-c_end)*C_CGS**2
            traces.append(dict(label=label,T=t,rho_b=100.,duration=1e13,
                omitted_species=missing,omitted_total=math.fsum(missing.values()),
                atomic_mass_factor_start=FrozenFreeEosMixture(a).atomic_mass_factor,
                atomic_mass_factor_end=c_end,strict_mapping_rejected=rejected,
                final_X=dict(zip(SPECIES,end.X)),gross_erg_g=b.gross_erg_g,
                atomic_reference_rest_mass_loss_erg_g=rest_loss,
                rest_loss_relative_to_gross=abs(rest_loss/b.gross_erg_g-1)))
    return dict(archive_SHA256=ARCHIVE_SHA256,driver_SHA256=digest(driver),
                frozen_supported=frozen,actual_burn_controls=traces,
                FreeEOS_NA_MU_minus_one=M_U_CGS*6.0221415e23-1,
                validated_evolving_eos=False)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive")
    p.add_argument("driver",type=lambda v:Path(v).resolve())
    a=p.parse_args()
    print(json.dumps(audit(a.archive,a.driver),indent=2))
