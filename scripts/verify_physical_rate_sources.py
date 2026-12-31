"""Research-only independent evaluated-rate and committed MESA raw-source audit.

No production rate replacement. Solar Fusion III threshold coefficients are
transcribed numerical evidence; MESA's committed raw-test output is hashed.
Neither comparison is a full physical-domain certification.
"""
import argparse
import hashlib
from importlib.resources import files
import json
import math
from pathlib import Path

from scipy.integrate import quad

from stel_evo.hydrogen import Abundances, REACTIONS, coefficients, evaluate
from stel_evo.microphysics import C_CGS,K_B_CGS,M_U_CGS

DATA=json.loads(files("stel_evo").joinpath("hydrogen_rates.json").read_text())
NUCLIDES={r["name"]:r for r in DATA["isotopes"]}
GRAPH={r["id"]:r for r in DATA["reactions"]}
# Herrera & Serenelli, DOI 10.5281/zenodo.13945119 (CC BY 4.0).
# Published display: S0 [MeV b], S' [b], S'' [b/MeV].
# None means no recommendation, NOT zero derivative or a valid fit.
SFIII={
    "pp":(4.09e-25,4.499e-24,9.898e-23),
    "he3he3":(5.21,-4.90,22.42),
    "c12p":(1.44e-3,2.71e-3,3.74e-2),
    "c13p":(6.1e-3,1.04e-2,9.20e-2),
    "n15pg":(4.0e-2,1.07e-1,1.84),
    "n15pa":(73.,3.37e2,1.32e4),
    "o16p":(1.092e-2,-4.9e-2,3.11e-1),
    "he3he4":(5.61e-4,-3.029e-4,None),
    "pd":(2.028e-7,None,None),
    "hep":(8.6e-23,None,None),
    "be7p":(2.05e-5,None,None),
    "n14p":(1.68e-3,None,None),
}
SFIII_PUBLISHED_MD5="77c28e007013f308157dd430d0975143"
MESA_COMMIT="c8c202662922a22b3efefa824473ad615c623afd"
MESA_TEST_SHA256="107c17cb2301f5910a50ab8c212c84ba5c256d359e586b7bf4865f1c561e7c7a"
MESA_REACTIONS_SHA256="3d906f219e836b1631436cd329bfb1d72fb0670f84ae5a48a64929b1d76348c9"
MESA_MAPPING={
    "pp":"r_h1_h1_wk_h2","pep":"r_h1_h1_ec_h2","pd":"r_h2_pg_he3",
    "he3he3":"r_he3_he3_to_h1_h1_he4","he3he4":"r_he3_ag_be7",
    "be7ec":"r_be7_wk_li7","li7p":"r_li7_pa_he4","be7p":"r_be7_pg_b8",
    "b8decay":"r_b8_wk_he4_he4","hep":"r_h1_he3_wk_he4",
    "c12p":"r_c12_pg_n13","c13p":"r_c13_pg_n14","n14p":"r_n14_pg_o15",
    "n15pa":"r_n15_pa_c12","n15pg":"r_n15_pg_o16","o16p":"r_o16_pg_f17",
    "o17pa":"r_o17_pa_n14",
}
MEV_ERG=1.602176634e-6
N_A=6.02214076e23
ALPHA=7.2973525643e-3
ELECTRON_U=0.000548579909065
AMU_MEV=M_U_CGS*C_CGS**2/MEV_ERG


def _nuclear_mass_g(name):
    # Atomic mass minus Z electron masses; atomic binding neglected.
    # This is adequate for these percent-level diagnostics, not a new mass
    # convention in the nuclear energy ledger.
    n=NUCLIDES[name]
    return M_U_CGS*(n["A"]+n["atomic_mass_excess_mev"]/AMU_MEV-n["Z"]*ELECTRON_U)


def gamow_integral(b,limit,linear,quadratic,*,tolerance=1e-11):
    """Dimensionless integral of a specified polynomial, no extrapolation claim.

    Integral (1 + linear*x + quadratic*x^2) exp(-x-b/sqrt(x)) dx
    from zero to limit. The exponent is rescaled at the Gamow peak.
    """
    if not all(math.isfinite(v) for v in (b,limit,linear,quadratic,tolerance)):
        raise ValueError("finite parameters required")
    if b<0 or limit<=0 or not 0<tolerance<1:
        raise ValueError("invalid quadrature domain")
    # Check polynomial positivity across the entire explicit integration
    # interval, including an internal minimum if present.
    critical=[0.,limit]
    if quadratic>0 and 0<-linear/(2*quadratic)<limit:
        critical.append(-linear/(2*quadratic))
    if min(1+linear*x+quadratic*x*x for x in critical)<=0:
        raise ValueError("nonpositive S-factor polynomial in integration interval")
    peak=(b/2)**(2/3) if b else 0.
    xstar=min(peak,limit)
    shift=xstar+b/math.sqrt(xstar) if b else 0.
    def f(x):
        if x==0 and b:
            return 0.
        return (1+linear*x+quadratic*x*x)*math.exp(-x-(b/math.sqrt(x) if b else 0.)+shift)
    val=quad(f,0,limit,epsabs=0,epsrel=tolerance,
             points=[peak] if 0<peak<limit else None,limit=250)[0]
    return val*math.exp(-shift)


def threshold_rate(reaction,temp,cutoff_mev,*,order=2,tolerance=1e-11):
    """S-factor polynomial control, not an evaluated full reaction rate."""
    if reaction not in SFIII or order not in (0,1,2) or not math.isfinite(temp) or temp<=0:
        raise ValueError("invalid threshold-rate request")
    if not math.isfinite(cutoff_mev) or cutoff_mev<=0:
        raise ValueError("explicit positive energy cutoff required")
    s0,s1,s2=SFIII[reaction]
    if (order>=1 and s1 is None) or (order==2 and s2 is None):
        raise ValueError("source derivative unavailable; request lower-order control explicitly")
    left,right=GRAPH[reaction]["reactants"]
    m1,m2=_nuclear_mass_g(left),_nuclear_mass_g(right)
    mu=m1*m2/(m1+m2)
    z1,z2=NUCLIDES[left]["Z"],NUCLIDES[right]["Z"]
    kt=K_B_CGS*temp
    kt_mev=kt/MEV_ERG
    b=math.sqrt(2*mu*C_CGS**2*(math.pi*ALPHA*z1*z2)**2/kt)
    linear=(s1/s0)*kt_mev if order>=1 else 0.
    quadratic=(s2/(2*s0))*kt_mev**2 if order==2 else 0.
    integral=gamow_integral(b,cutoff_mev/kt_mev,linear,quadratic,tolerance=tolerance)
    # Change integration variable E=kT*x; one MeV b = MEV_ERG*1e-24 erg cm².
    value=N_A*math.sqrt(8/(math.pi*mu*kt))*s0*MEV_ERG*1e-24*integral
    if not math.isfinite(value) or value<=0:
        raise ValueError("unresolved threshold rate")
    return value,(b/2)**(2/3)*kt_mev


def sfiii_pep_per_rho_ye(t6):
    """Solar Fusion III Eq20, strict stated source temperature interval."""
    if not math.isfinite(t6) or not 10<t6<16:
        raise ValueError("SFIII electron capture recommendation valid only 10<T6<16")
    return 1.130e-4*t6**(-.5)*(1+.02*(t6-16))


def sfiii_be7_per_rho_ye(t6):
    """Solar Fusion III Eq21, historical recommended per-electron-density rate."""
    if not math.isfinite(t6) or not 10<t6<16:
        raise ValueError("SFIII electron capture recommendation valid only 10<T6<16")
    return 5.60e-9*t6**(-.5)*(1+.004*(t6-16))


def cf88_pp_pep(t6):
    """Historical analytic evaluated rate controls identified in MESA ratelib.

    These are the historical CF88-type numerical parameterizations identified
    in the pinned MESA source (not a separately retrieved CF88 table), used
    to distinguish source-version change from a normalization error.
    Only this narrow audit interval is admitted.
    """
    if not math.isfinite(t6) or not 10<t6<16:
        raise ValueError("historical comparison restricted to SFIII overlap")
    t9=t6/1e3
    u=t9**(1/3)
    exponent=math.exp(-3.380/u)
    pp=4.01e-15*t9**(-2/3)*exponent*(1+.123*u+1.09*u*u+.938*t9)
    pep=1.36e-20*t9**(-7/6)*exponent*(1-.729*u+9.82*u*u)
    return pp,pep


def _fortran_float(value):
    return float(value.replace("D","E"))


def parse_mesa_raw(text):
    """Read only the first raw group in the pinned upstream test output."""
    tables={}
    current=None
    mapping=set(MESA_MAPPING.values())
    for line in text.splitlines():
        p=line.split()
        if line.strip()=="done" and current is not None:
            break
        if len(p)==2 and p[0]=="temp":
            current=_fortran_float(p[1])
            if current in tables:
                raise ValueError("duplicate upstream raw temperature")
            tables[current]={}
        if current is not None and len(p)==2 and p[0] in mapping:
            if p[0] in tables[current]:
                raise ValueError("duplicate upstream raw reaction")
            tables[current][p[0]]=_fortran_float(p[1])
    return tables


def mesa_comparison(path):
    raw=Path(path).read_bytes()
    if hashlib.sha256(raw).hexdigest()!=MESA_TEST_SHA256:
        raise ValueError("pinned MESA raw test output checksum mismatch")
    tables=parse_mesa_raw(raw.decode("ascii"))
    report=[]
    for temp in (1e7,3.1622776601683773e7):
        rows=tables.get(temp,{})
        rates=coefficients(temp)
        for reaction,handle in MESA_MAPPING.items():
            reference=rows.get(handle)
            if reference is None or not math.isfinite(reference) or reference<=0:
                raise ValueError("missing or nonpositive MESA raw reference "+handle)
            candidate=float(rates[REACTIONS.index(reaction)])
            report.append(dict(temp_k=temp,reaction=reaction,mesa_handle=handle,
                               candidate=candidate,upstream_committed_raw=reference,
                               candidate_over_reference_minus_one=candidate/reference-1))
    return report


def mesa_screening_metadata(path):
    raw=Path(path).read_bytes()
    if hashlib.sha256(raw).hexdigest()!=MESA_REACTIONS_SHA256:
        raise ValueError("pinned MESA reaction metadata checksum mismatch")
    result={}
    for line in raw.decode("ascii").splitlines():
        name=line[:35].strip()
        if name not in (MESA_MAPPING["pp"],MESA_MAPPING["pep"]):
            continue
        if name in result:
            raise ValueError("duplicate pp/pep metadata")
        # Fixed columns documented in upstream file header. Rho column is
        # number of entrance particles, so net density power is column-1.
        result[name]=dict(ye_exponent=int(line[143:149].strip() or 0),
                          rho_exponent=int(line[149:155].strip())-1,
                          screening_ions=[line[a:b].strip() for a,b in
                                          ((155,160),(161,166),(167,172)) if line[a:b].strip()])
    if set(result)!={MESA_MAPPING["pp"],MESA_MAPPING["pep"]}:
        raise ValueError("missing pp/pep metadata")
    return result


def create_report(mesa_path=None,mesa_reactions=None):
    report={
        "scope":"research source/fit comparisons, not production or M3 acceptance",
        "rate_sha256":DATA["rate_sha256"],
        "sfiii":"https://arxiv.org/html/2405.06470v2",
        "sfiii_dataset":"https://doi.org/10.5281/zenodo.13945119",
        "sfiii_dataset_published_md5":SFIII_PUBLISHED_MD5,
        "sfiii_dataset_bytes_verified":False,
        "threshold_controls":[],"electron_capture_controls":[],
        "mesa_commit":MESA_COMMIT,"mesa_committed_raw_sha256":MESA_TEST_SHA256,
        "mesa_executable_run_here":False,
        "mesa_raw_comparisons":None,"mesa_pp_pep_metadata":None,
        "mesa_reactions_sha256":MESA_REACTIONS_SHA256,
    }
    for temp in (5e6,1e7,1.5e7,2.5e7,4e7):
        rates=coefficients(temp)
        for reaction,s in SFIII.items():
            order=2 if s[2] is not None else 1 if s[1] is not None else 0
            rate,peak=threshold_rate(reaction,temp,.1,order=order)
            lower,_=threshold_rate(reaction,temp,.06,order=order)
            upper,_=threshold_rate(reaction,temp,.15,order=order)
            tight,_=threshold_rate(reaction,temp,.1,order=order,tolerance=1e-13)
            previous,_=threshold_rate(reaction,temp,.1,order=max(order-1,0))
            candidate=float(rates[REACTIONS.index(reaction)])
            report["threshold_controls"].append(dict(reaction=reaction,temp_k=temp,
                published_coefficients=s,polynomial_order=order,complete_second_order=order==2,
                candidate_source_labels=[v["label"] for v in GRAPH[reaction]["sets"]],
                reference_100kev=rate,candidate_reaclib=candidate,
                candidate_over_control_minus_one=candidate/rate-1,peak_kev=peak*1e3,
                cutoff_60kev_over_100_minus_one=lower/rate-1,
                cutoff_150kev_over_100_minus_one=upper/rate-1,
                prior_order_over_selected_minus_one=previous/rate-1 if order else None,
                tighter_quadrature_over_default_minus_one=tight/rate-1))
    a=Abundances.from_mass_fractions({"p":.7,"he4":.3})
    for t6 in (10.1,12.,14.,15.9):
        rates=coefficients(t6*1e6)
        pp,pep=(float(rates[REACTIONS.index(n)]) for n in ("pp","pep"))
        old_pp,old_pep=cf88_pp_pep(t6)
        sf=sfiii_pep_per_rho_ye(t6)
        for rho in (1.,10.,100.,200.):
            bare=evaluate(rho,t6*1e6,a,screening="none")
            screened=evaluate(rho,t6*1e6,a,screening="weak_debye")
            i,j=REACTIONS.index("pp"),REACTIONS.index("pep")
            def ratio(state):
                return float(state.flux[j]/state.flux[i])/(rho*a.electron_fraction)
            report["electron_capture_controls"].append(dict(temp_mk=t6,rho_cgs=rho,
                x_h=.7,x_he=.3,ye=a.electron_fraction,
                sfiii_eq20_per_rho_ye=sf,bare_per_rho_ye=ratio(bare),
                screened_per_rho_ye=ratio(screened),
                screening_ratio=ratio(screened)/ratio(bare),
                bare_over_eq20_minus_one=ratio(bare)/sf-1,
                screened_over_eq20_minus_one=ratio(screened)/sf-1,
                reaclib_pep_over_cf88_minus_one=pep/old_pep-1,
                cf88_ratio_over_eq20_minus_one=old_pep/old_pp/sf-1,
                reaclib_be7_over_eq21_minus_one=float(rates[REACTIONS.index("be7ec")])/sfiii_be7_per_rho_ye(t6)-1))
    if mesa_path is not None:
        report["mesa_raw_comparisons"]=mesa_comparison(mesa_path)
    if mesa_reactions is not None:
        report["mesa_pp_pep_metadata"]=mesa_screening_metadata(mesa_reactions)
    return report


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--mesa-test-output",type=Path)
    parser.add_argument("--mesa-reactions-list",type=Path)
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    report=create_report(args.mesa_test_output,args.mesa_reactions_list)
    args.output.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    print(f"{len(report['threshold_controls'])} threshold, {len(report['electron_capture_controls'])} capture, "
          f"{len(report['mesa_raw_comparisons'] or [])} MESA committed raw controls")
