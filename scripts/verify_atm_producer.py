"""Qualify and export an actual accepted manufactured fixed-radius endpoint.

Run with an installed STEL-EVO package and an exact source revision. The
reference and prescribed run policy were frozen before the first new solve.
No STEL-ATM imports and no automatic producer retry/parameter adjustment.
"""
import argparse
import hashlib
from importlib.resources import files
import json
import math
from pathlib import Path
import re

import numpy as np

from atm_producer_reference import (
    CASE_ID, CONSTANTS, CONSTANTS_ID, ENDPOINT_REL, LEGACY_M_U, MATCH_REL,
    MAX_ATMOSPHERE_M, MAX_GAMMA, MAX_NODES, MAX_THICKNESS_R, MU, PERTURB,
    PROFILE_REL, RHO_C, RUNS, T_C, TAU, XI, XYZ, geometry, profile, reference,
)
from stel_evo.microphysics import Composition, ConstantHeating, ConstantOpacity
from stel_evo.structure import GreyBoundary, Scales, StructureGuess, solve_structure


UNITS = {
    "mass_g":"g","radius_cm":"cm","luminosity_erg_s":"erg s^-1",
    "gas_pressure_dyn_cm2":"dyn cm^-2","temperature_K":"K",
    "density_g_cm3":"g cm^-3","matching_tau":"1","k_B":"erg K^-1",
    "m_u":"g","G":"cm^3 g^-1 s^-2","c":"cm s^-1",
    "sigma_SB":"erg s^-1 cm^-2 K^-4","mean_molecular_weight":"1",
    "X":"1","Y":"1","Z":"1","opacity_cm2_g":"cm^2 g^-1",
    "tau":"1","top_pressure_dyn_cm2":"dyn cm^-2",
    "bottom_intensity_erg_s_cm2_sr":"erg s^-1 cm^-2 sr^-1",
    "top_incoming_erg_s_cm2_sr":"erg s^-1 cm^-2 sr^-1",
}


def _digest(data):
    return hashlib.sha256(json.dumps(data,sort_keys=True,separators=(",",":"),
                 ensure_ascii=True,allow_nan=False).encode("ascii")).hexdigest()


def _source_manifest():
    pkg=files("stel_evo")
    paths={f"src/stel_evo/{name}":pkg.joinpath(name)
           for name in ("structure.py","microphysics.py","transport.py")}
    for name in ("atm_producer_reference.py","verify_atm_producer.py"):
        paths[f"scripts/{name}"]=Path(__file__).with_name(name)
    return {key:hashlib.sha256(path.read_text(encoding="utf-8").encode("utf-8")).hexdigest()
            for key,path in sorted(paths.items())}


def _json_finite(obj):
    # Preserve a rejected trace even if a diagnostic value is nonfinite.
    if isinstance(obj,float) and not math.isfinite(obj):
        return repr(obj)
    if isinstance(obj,dict):
        return {k:_json_finite(v) for k,v in obj.items()}
    if isinstance(obj,(list,tuple)):
        return [_json_finite(v) for v in obj]
    return obj


def _relative(actual,expected):
    return abs(actual/expected-1)


def _measure(p,evaluate,ref,settings):
    m=p.matching
    if m.eos_constants_id!=CONSTANTS_ID or m.constants_cgs!=CONSTANTS:
        raise ValueError("producer did not use the exact declared constants")
    if m.tau!=TAU or m.radius_cm!=ref["R"] or m.radius_cm!=p.radius_cm[-1]:
        raise ValueError("actual matching geometry differs from the frozen boundary")
    if (m.mass_g!=p.mass_g[-1] or m.luminosity_erg_s!=p.luminosity_erg_s[-1]
            or m.pressure_cgs!=p.pressure_cgs[-1] or m.temperature_k!=p.temperature_k[-1]):
        raise ValueError("actual matching metadata differs from profile")
    if not (p.max_rms_residual<=settings["tolerance"] and
            p.boundary_residual<=settings["tolerance"]):
        raise ValueError("producer residual gate failed")
    if (p.original_coordinate_rms is None or p.original_boundary_residual is None
            or max(*p.original_coordinate_rms,p.original_boundary_residual)>settings["tolerance"]):
        raise ValueError("original-coordinate gate failed")
    xi=p.radius_cm/ref["R"]*XI
    expected=profile(evaluate,ref,xi)
    noncentral=xi>=.02
    errors={}
    for name in ("mass_g","luminosity_erg_s","pressure_cgs","temperature_k","density_cgs"):
        mask=noncentral if name in ("mass_g","luminosity_erg_s") else slice(None)
        errors[name]=float(np.max(_relative(getattr(p,name)[mask],expected[name][mask])))
    errors["radiative_gradient"]=float(np.max(_relative(p.nabla_rad,.25)))
    if max(errors.values())>PROFILE_REL or np.any(p.convective):
        raise ValueError("producer independent profile/radiative control failed")
    if not np.all(p.opacity_cgs==ref["kappa"]) or not np.all(p.heating_cgs==ref["epsilon"]):
        raise ValueError("manufactured constant opacity/heating model not preserved")
    endpoint={"R":m.radius_cm,"M":m.mass_g,"P":m.pressure_cgs,"T":m.temperature_k,
              "rho":float(p.density_cgs[-1]),"L":m.luminosity_erg_s,
              "g":m.gravity_cgs,"Teff":m.effective_temperature_k,
              "kappa":float(p.opacity_cgs[-1])}
    end_errors={key:_relative(value,ref[key]) for key,value in endpoint.items()}
    if settings["name"]!="base" and max(end_errors.values())>ENDPOINT_REL:
        raise ValueError("producer fine endpoint independent reference gate failed")
    return {"name":settings["name"],"solver_nodes":p.solver_nodes,
            "max_rms_residual":p.max_rms_residual,"boundary_residual":p.boundary_residual,
            "original_coordinate_rms":p.original_coordinate_rms,
            "original_boundary_residual":p.original_boundary_residual,
            "profile_errors":errors,"endpoint_errors":end_errors,"endpoint":endpoint}


def _atmosphere_match(endpoint):
    R,M,P,T,rho,L,g,Teff,k=(endpoint[name] for name in
        ("R","M","P","T","rho","L","g","Teff","kappa"))
    gravity=CONSTANTS["G"]*M/R**2
    F=L/(4*math.pi*R**2)
    teff=(F/CONSTANTS["sigma_SB"])**.25
    t_match=teff*(.75*(TAU+2/3))**.25
    top=P-gravity*TAU/k
    gamma=k*F/(CONSTANTS["c"]*gravity)
    if not all(math.isfinite(v) and v>0 for v in (R,M,P,T,rho,L,g,Teff,k,top)):
        raise ValueError("actual producer matching pressure or physical endpoint invalid")
    if gamma>MAX_GAMMA:
        raise ValueError("actual producer Gamma above model bound")
    p_match=top+gravity*TAU/k
    density=p_match*MU*CONSTANTS["m_u"]/(CONSTANTS["k_B"]*t_match)
    relative={"g":_relative(g,gravity),"Teff":_relative(Teff,teff),
              "P":_relative(P,p_match),"T":_relative(T,t_match),"rho":_relative(rho,density),
              "own_eos_density":_relative(rho,P*MU*CONSTANTS["m_u"]/(CONSTANTS["k_B"]*T))}
    if max(relative.values())>MATCH_REL:
        raise ValueError("actual producer endpoint fails frozen M2 point match")
    geom=geometry(top,teff,k,M,R,gravity)
    if geom["depth_over_R"]>MAX_THICKNESS_R or geom["atm_mass_M"]>MAX_ATMOSPHERE_M:
        raise ValueError("actual producer aperture is not a thin/light atmosphere")
    return {"F_ref":F,"Ptop":top,"Gamma":gamma,"relative_residuals":relative,**geom}


def _request(p,endpoint,match,version,sources):
    """Only actual accepted fine profile and actual model metadata enter request."""
    r={"schema":"stel-surface-request-v1",
       "model":"plane_parallel_static_eddington_grey_ideal_gas",
       "units":dict(UNITS),
       "endpoint":{"mass_g":endpoint["M"],"radius_cm":endpoint["R"],
           "luminosity_erg_s":endpoint["L"],"gas_pressure_dyn_cm2":endpoint["P"],
           "temperature_K":endpoint["T"],"density_g_cm3":endpoint["rho"],
           "matching_tau":p.matching.tau},
       "eos":{"model":"ideal_gas_constant_mean_molecular_weight","pressure_kind":"gas_only",
              "constants_id":p.matching.eos_constants_id,"constants_cgs":p.matching.constants_cgs},
       "composition":{"kind":"mass_fractions_xyz","mean_molecular_weight":p.composition.mu,
                      "mass_fractions":{key:getattr(p.composition,key) for key in ("X","Y","Z")}},
       "opacity":{"atmosphere_kind":"constant_grey_true_absorption",
                  "interface_kind":"grey_true_absorption","opacity_cm2_g":endpoint["kappa"],
                  "interior_law":"manufactured_n3_prescribed_constant_grey_true_absorption"},
       "atmosphere":{"tau":[0.,1e-6,.001,.1,2/3,1.,TAU],"top_pressure_dyn_cm2":match["Ptop"],
                     "geometry_subdivisions":512,"angular_nodes":256,
                     "bottom_condition":"continuation","bottom_intensity_erg_s_cm2_sr":None,
                     "top_incoming_erg_s_cm2_sr":0.,"manufactured_only":False},
       "provenance":{"engine":"stel-evo","version":version,
                     "source_kind":"source_manifest_sha256","source_sha256":_digest(sources),
                     "case_id":CASE_ID,"scope":"accepted_manufactured_interior_endpoint"}}
    r["request_sha256"]=_digest(r)
    return r


def qualify(version, diagnostics=None):
    if re.fullmatch("[0-9a-f]{40}",version) is None:
        raise ValueError("producer version must be exact 40-hex source revision")
    evaluate,ref,independent=reference()
    comp=Composition(*XYZ)
    boundary=GreyBoundary(ref["R"],ref["P"],TAU)
    scales=Scales(RHO_C,T_C,ref["epsilon"])
    opacity=ConstantOpacity(ref["kappa"])
    heating=ConstantHeating(ref["epsilon"])
    xi=XI*np.unique(np.r_[0.,np.geomspace(1e-6,.05,128),np.linspace(.05,1.,2049)])
    seed=profile(evaluate,ref,xi)
    seed_fields=("radius_cm","mass_g","pressure_cgs","temperature_k","luminosity_erg_s")
    measured=[]
    fine=None
    for s in RUNS:
        perturb=PERTURB if s["name"]=="perturbed" else {}
        guess=StructureGuess(**{key:seed[key]*perturb.get(key,1.) for key in seed_fields})
        print("START",s["name"],flush=True)
        try:
            actual=solve_structure(boundary,scales,comp,opacity,heating,initial_guess=guess,
                        eos_constants_id=CONSTANTS_ID,max_nodes=MAX_NODES,
                        center_departure_coordinates=True,
                        **{k:v for k,v in s.items() if k!="name"})
        except Exception as exc:
            if diagnostics is not None:
                diagnostics.append({"stage":s["name"],"failure":str(exc),
                                    "calls":getattr(exc,"diagnostics",())})
            raise
        if diagnostics is not None:
            diagnostics.append({"stage":s["name"],"calls":actual.dual_metric_diagnostics})
        measured.append(_measure(actual,evaluate,ref,s))
        print("ACCEPTED",json.dumps(measured[-1],allow_nan=False),flush=True)
        if s["name"]=="fine":
            fine=actual
    fine_endpoint=measured[1]["endpoint"]
    parity={key:_relative(val,fine_endpoint[key]) for key,val in measured[2]["endpoint"].items()}
    if max(parity.values())>ENDPOINT_REL:
        raise ValueError("independent seed perturbation changes fine endpoint beyond gate")
    match=_atmosphere_match(fine_endpoint)
    sources=_source_manifest()
    req=_request(fine,fine_endpoint,match,version,sources)
    # Contrast old published m_u at the same actual P/T without adjusting
    # either returned state: exact old/new identity must fail the M2 gate.
    legacy_density=fine_endpoint["P"]*MU*LEGACY_M_U/(CONSTANTS["k_B"]*fine_endpoint["T"])
    ratio=fine_endpoint["rho"]/legacy_density
    expected_ratio=CONSTANTS["m_u"]/LEGACY_M_U
    if _relative(ratio,expected_ratio)>MATCH_REL or _relative(ratio,1.)<=MATCH_REL:
        raise ValueError("legacy constants contrast does not discriminate")
    metrics={"case":CASE_ID,"producer_version":version,"source_manifest":sources,
             "source_manifest_sha256":req["provenance"]["source_sha256"],
             "request_sha256":req["request_sha256"],"reference_endpoint":ref,
             "independent_relative_errors":independent,"actual_solves":measured,
             "perturbed_fine_endpoint_relative":parity,"actual_atmosphere_match":match,
             "legacy_constants_raw_density_ratio":ratio,
             "legacy_constants_expected_ratio":expected_ratio,
             "legacy_constants_normalized_residual":_relative(ratio,expected_ratio),
             "legacy_constants_compatible":False,
             "scope":"accepted_manufactured_interior_endpoint_not_stellar_validation"}
    return req,metrics


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--producer-version",required=True)
    parser.add_argument("--output-dir",type=Path,required=True)
    parser.add_argument("--diagnostics-file",type=Path,required=True)
    args=parser.parse_args()
    if args.output_dir.exists():
        parser.error("output directory already exists")
    if args.diagnostics_file.exists():
        parser.error("diagnostics file already exists")
    diagnostics=[]
    try:
        request,metrics=qualify(args.producer_version,diagnostics)
    finally:
        args.diagnostics_file.write_text(json.dumps(_json_finite(diagnostics),indent=2,allow_nan=False)+"\n",
                                         encoding="utf-8")
    args.output_dir.mkdir(parents=True,exist_ok=False)
    (args.output_dir/"request.json").write_text(json.dumps(request,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    (args.output_dir/"report.json").write_text(json.dumps(metrics,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    print(json.dumps(metrics,indent=2,allow_nan=False))
