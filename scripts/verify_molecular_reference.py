"""Compare caller-owned author NATA source with independent ideal H/He/H2.

Source license restrictions require user-supplied external files, never bundled.
The source is actually executed, not an invented or fitted comparator.
"""
import argparse
from dataclasses import asdict
from hashlib import sha256
import json
import math
from pathlib import Path
import shutil
import subprocess
import tempfile

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq, root
from stel_evo.molecular_reference import (
    load_partitions,evaluate_molecular_hhe, SOURCE_HASHES, SOURCE_COMMIT,
    SPECIES, A, MU, K, H, ME, EV, M_H_NEUTRAL,M_HE_NEUTRAL, _table,
)
from stel_evo.ionization_reference import H_ION_EV, HE1_ION_EV, HE2_ION_EV
from stel_evo.molecular_reference import H_AFFINITY_EV

NATA_COMMIT="1f9b73e78600d4085a7e2cf45313aa6aef9afa2a"
NATA_HASHES={
    "nata_eos_module.f90":"160f0cd03e8461bf0676a2519687b7fb9ce0f8d3a8ccce4f0fc215f812babfa0",
    "nata_eos_driver.f90":"7b0f12018263e7028acbe7f5f619bc2694730f28eba5bf9b412d4495ca41d50b",
    "Nata_eos.input":"ee5b02d2a0c7d00f8a27c83b9ac29aa5b7521cef29655dff051a170209425151",
}
TABLE7_HASH="3e5844e25d50d2d175b2b59d751aee47d2a933e2de27995972037a8dbe340000"
# Original wrapper; author source files are unchanged.
WRAPPER="""program probe
use nata_eos_module, only: dp,fd_saha_partial_state
use nata_eos_driver, only: nata_eos_driver_init,nata_eos_driver_shutdown
implicit none
real(dp) :: r,t,x,y,p,u,s,mu,eta,ye,h2,h,hp,hm,he,hep,hepp
real(dp) :: pn,pl,pr,pc,px,pb,neutral,gamma
integer :: ierr,ios
call nata_eos_driver_init(ierr)
if(ierr/=0) stop 2
do
 read(*,*,iostat=ios) r,t,x,y
 if(ios<0) exit
 if(ios/=0) stop 3
 call fd_saha_partial_state(r,t,x,y,0._dp,0._dp,.true.,p,u,s,mu,eta,ye,h2,h,hp,hm,he,hep,hepp,ierr, &
    pn,pl,pr,pc,px,pb,neutral,gamma)
 write(*,'(A,1X,23ES25.16E3,1X,I0)') 'RESULT',p,u,s,mu,eta,ye,h2,h,hp,hm,he,hep,hepp, &
    pn,pl,pr,pc,px,pb,neutral,gamma,1-h2-h-hp-hm,1-he-hep-hepp,ierr
enddo
call nata_eos_driver_shutdown()
end program
"""

def compile_probe(source,work,compiler,args,cc):
    for name,digest in NATA_HASHES.items():
        path=source/name
        if sha256(path.read_bytes()).hexdigest()!=digest:
            raise ValueError("NATA source hash mismatch: "+name)
        shutil.copyfile(path,work/name)
    (work/"probe.f90").write_text(WRAPPER)
    for path in ("nata_eos_module.f90","nata_eos_driver.f90","probe.f90"):
        subprocess.run([compiler,*args,"-O2","-ffree-line-length-none","-fopenmp","-fbounds-check","-c",path],cwd=work,check=True,timeout=120)
    subprocess.run([cc,"-o","probe","nata_eos_module.o","nata_eos_driver.o","probe.o",
                    "-l:libgfortran.so.5","-l:libquadmath.so.0","-l:libgomp.so.1","-lm"],cwd=work,check=True,timeout=120)


def native(work,states):
    inp="".join(" ".join(f"{v:.17g}" for v in q)+"\n" for q in states)
    proc=subprocess.run([str(work/"probe")],cwd=work,input=inp,text=True,capture_output=True,check=True,timeout=120)
    rows=[line.split()[1:] for line in proc.stdout.splitlines() if line.startswith("RESULT ")]
    if len(rows)!=len(states):
        raise ValueError("missing native results")
    names=("pressure","energy","entropy","mu","eta","ye","h2","h","hp","hm","he","hep","hepp","p_none","p_lep","p_rad","p_coul","p_exc","p_h2bind","neutral","gamma_bar","omitted_h","omitted_he")
    out=[]
    for row in rows:
        values=np.asarray([float(v) for v in row[:-1]])
        if len(values)!=len(names) or int(row[-1])!=0 or not np.isfinite(values).all():
            raise ValueError("invalid native source response")
        out.append(dict(zip(names,map(float,values))))
    return out


def source_partition_checks(directory,parts):
    # Independently reconstruct pressure mass-action constant from published
    # partition nodes and compare separately published log10 pK in SI Pa.
    raw=(directory/"table7_vNov2022.dat").read_bytes()
    if sha256(raw).hexdigest()!=TABLE7_HASH:
        raise ValueError("independent equilibrium table hash mismatch")
    lines=raw.decode("ascii").splitlines()
    axis=np.array([float(v) for v in lines[2].split()[2:]])
    row=[v.split()[1:] for v in lines if v.split() and v.split()[0]=="H2"]
    if len(row)!=1:raise ValueError("missing pressure equilibrium row")
    eq=np.asarray([float(v) for v in row[0]])
    tm,mol=_table((directory/"table6.dat").read_bytes(),("H2",))
    ta,h=_table((directory/"table8_vNov2022.dat").read_bytes(),("H_I",))
    if not np.array_equal(axis,tm) or not np.array_equal(axis,ta):raise ValueError("source axes differ")
    use=(axis>=1500)&(axis<=10000)
    t=axis[use];mred=M_H_NEUTRAL/2
    kn=(2*math.pi*mred*K*t/H**2)**1.5*h["H_I"][use]**2/mol["H2"][use]*np.exp(-parts.dissociation_ev*EV/(K*t))
    delta=np.log10(kn*K*t/10)-eq[use]
    grid=np.log(axis[axis>=1000]);vals=np.log(mol["H2"][axis>=1000])
    withheld=[]
    for i in range(1,len(grid)-1):
        mask=np.arange(len(grid))!=i
        fit=CubicSpline(grid[mask],vals[mask])
        withheld.append(float(math.exp(float(fit(grid[i]))-vals[i])-1))
    if max(abs(delta))>5e-4 or max(abs(v) for v in withheld)>.002:
        raise ValueError("independent source partition consistency failed")
    return dict(pressure_constant_nodes=len(t),max_log10_pa_residual=float(max(abs(delta))),
                max_withheld_partition_relative=max(abs(v) for v in withheld))


def independent_equilibrium(rho,t,x,y,p,reference):
    """Solve three independent chemical-potential constraints in log activities.

    Does not use the candidate hydrogen quadratic or electron scalar root.
    Seed from neutral ideal estimates and electron Saha estimate, not candidate.
    """
    m=np.array([M_H_NEUTRAL,2*M_H_NEUTRAL,M_H_NEUTRAL,M_H_NEUTRAL,M_HE_NEUTRAL,M_HE_NEUTRAL,M_HE_NEUTRAL,ME])
    e=EV*np.array([0.,-p.dissociation_ev,H_ION_EV,-H_AFFINITY_EV,0.,HE1_ION_EV,HE1_ION_EV+HE2_ION_EV,0.])
    logz=np.array([float(q(math.log(t))) for q in p.curves])-3*np.log(H/np.sqrt(2*math.pi*m*K*t))-e/(K*t)
    target=np.array([rho*x/M_H_NEUTRAL,rho*y/M_HE_NEUTRAL])
    # lambda_H and lambda_He estimated from molecular or atomic ideal limit;
    # charge multiplier from a neutral H Saha electron estimate.
    lh=min(math.log(target[0])-logz[0],(math.log(target[0]/2)-logz[1])/2)
    lhe=math.log(target[1])-logz[4]
    lcharge=(logz[7]-logz[2]-lh)/2
    def quantities(v):
        n=np.exp(np.clip(logz+A.T@v,-700,700))
        return n
    def res(v):
        n=quantities(v);h,he,_=A@n
        pos=n[2]+n[5]+2*n[6];neg=n[3]+n[7]
        return np.array([math.log(h/target[0]),math.log(he/target[1]),math.log(pos/neg)])
    fit=root(res,[lh,lhe,lcharge],tol=1e-11)
    if max(abs(res(fit.x)))>1e-9:
        raise ValueError("independent chemical potential equilibrium failed")
    n=quantities(fit.x)
    return float(max(abs(np.log(n)-np.log(reference.species_number_cm3))))


def derivative_check(r,t,x,y,parts):
    def ev(r,t,zero="neutral_molecules"):
        return evaluate_molecular_hhe(r,t,x,y,parts,radiation=True,
                    mass_convention="neutral_atomic_reference",energy_zero=zero)
    q=ev(r,t);h=1e-4
    rp,rm=ev(r*math.exp(h),t),ev(r*math.exp(-h),t)
    tp,tm=ev(r,t*math.exp(h)),ev(r,t*math.exp(-h))
    pd=r*(rp.helmholtz_erg_g-rm.helmholtz_erg_g)/(2*h)
    sd=-(tp.helmholtz_erg_g-tm.helmholtz_erg_g)/(2*h*t)
    cv=(tp.internal_energy_erg_g-tm.internal_energy_erg_g)/(2*h*t)
    maxwell=(rp.internal_energy_erg_g-rm.internal_energy_erg_g)/(2*h)-(q.pressure_cgs/r)*(1-q.chi_t)
    # entropy-fixed temperature inversion, independent of analytic derivatives.
    def adiabatic(rr):
        tt=math.exp(brentq(lambda v:ev(rr,math.exp(v)).entropy_erg_g_k/q.entropy_erg_g_k-1,
                   math.log(t)-4*h,math.log(t)+4*h,xtol=1e-13))
        return ev(rr,tt).pressure_cgs
    gamma=(math.log(adiabatic(r*math.exp(h)))-math.log(adiabatic(r*math.exp(-h))))/(2*h)
    atom=ev(r,t,"neutral_atoms")
    errors=dict(pressure=abs(pd/q.pressure_cgs-1),entropy=abs(sd/q.entropy_erg_g_k-1),
        cv=abs(cv/q.cv_erg_g_k-1),maxwell=abs(maxwell)/(q.pressure_cgs/r),gamma1=abs(gamma/q.gamma1-1),
        gauge_u=abs((q.internal_energy_erg_g-atom.internal_energy_erg_g)/q.molecular_zero_offset_erg_g-1),
        gauge_f=abs((q.helmholtz_erg_g-atom.helmholtz_erg_g)/q.molecular_zero_offset_erg_g-1),
        gauge_cv=abs(q.cv_erg_g_k/atom.cv_erg_g_k-1),mass_action=independent_equilibrium(r,t,x,y,parts,q))
    if max(errors.values())>2e-5:
        raise ValueError(f"independent derivative/chemical check failed {r,t,x}: {errors}")
    return errors


def run(source,partition_directory,compiler,args,cc):
    parts=load_partitions(partition_directory)
    checks=source_partition_checks(partition_directory,parts)
    rows=[];reject=[];derivatives=[]
    for x in (.25,.725):
        y=1-x
        for r in (2e-10,1e-8,5e-7):
            for t in (2200.,2800.,3548.133892,4500.,6000.,7500.):
                try:
                    st=evaluate_molecular_hhe(r,t,x,y,parts,radiation=True,mass_convention="neutral_atomic_reference",energy_zero="neutral_molecules")
                except ValueError as exc:
                    reject.append(dict(rho=r,t=t,x=x,reason=str(exc)));continue
                derivatives.append(derivative_check(r,t,x,y,parts))
                rows.append(dict(rho=r,t=t,x=x,y=y,reference=asdict(st)))
    # Exact negative control inside the nominal rectangular box, but outside
    # weak-coupling applicability. This is not a silently dropped row.
    try:
        evaluate_molecular_hhe(1e-6,8000.,.725,.275,parts,radiation=True,
            mass_convention="neutral_atomic_reference",energy_zero="neutral_molecules")
    except ValueError as exc:
        if "guard" not in str(exc):raise
        reject.append(dict(rho=1e-6,t=8000.,x=.725,reason=str(exc)))
    else:raise ValueError("negative weak-coupling control was accepted")
    # Include exact source-paper comparison state at upper allowed density.
    x,y=.725,.275;r,t=1e-6,10**3.55
    rows.append(dict(rho=r,t=t,x=x,y=y,reference=asdict(evaluate_molecular_hhe(r,t,x,y,parts,
                radiation=True,mass_convention="neutral_atomic_reference",energy_zero="neutral_molecules"))))
    with tempfile.TemporaryDirectory(prefix="nata-eos-") as tmp:
        work=Path(tmp);compile_probe(source,work,compiler,args,cc)
        states=[]
        h=1e-4
        for d in rows:
            r,t,x,y=(d[k] for k in ("rho","t","x","y"))
            states.append((r,t,x,y))
            for delta in (h,h/2):
                states.extend([(r,t*math.exp(delta),x,y),(r,t*math.exp(-delta),x,y),
                               (r*math.exp(delta),t,x,y),(r*math.exp(-delta),t,x,y)])
        native_rows=native(work,states)
        for i,d in enumerate(rows):
            n=native_rows[9*i];r,t=d["rho"],d["t"];q=d["reference"]
            def native_derivatives(delta,probes):
                tp,tm,rp,rm=probes
                cv=(tp["energy"]-tm["energy"])/(2*delta*t)
                chi_t=(math.log(tp["pressure"])-math.log(tm["pressure"]))/(2*delta)
                chi_r=(math.log(rp["pressure"])-math.log(rm["pressure"]))/(2*delta)
                gamma=chi_r+chi_t**2*n["pressure"]/(r*t*cv)
                if not all(math.isfinite(v) and v>0 for v in (cv,gamma)):raise ValueError("unstable native derivative")
                return dict(cv=cv,gamma1=gamma,chi_rho=chi_r,chi_t=chi_t,
                    maxwell_relative=((rp["energy"]-rm["energy"])/(2*delta)-n["pressure"]/r*(1-chi_t))/(n["pressure"]/r))
            coarse=native_derivatives(h,native_rows[9*i+1:9*i+5])
            fine=native_derivatives(h/2,native_rows[9*i+5:9*i+9])
            n.update(fine)
            d["native_derivative_refinement"]={k:float(fine[k]/coarse[k]-1) for k in ("cv","gamma1","chi_rho","chi_t")}
            d["native_maxwell_change"]=fine["maxwell_relative"]-coarse["maxwell_relative"]
            d["native"]=n
            d["relative"]={k:q[a]/n[b]-1 for k,a,b in (
                ("pressure","pressure_cgs","pressure"),("energy","internal_energy_erg_g","energy"),
                ("cv","cv_erg_g_k","cv"),("gamma1","gamma1","gamma1"))}
            d["h2_absolute"]=q["h2_nuclear_fraction"]-n["h2"]
    return dict(scope="bounded fixed-composition ideal H/He/H2 local LTE; comparison, not certified EOS",
        source_hashes=SOURCE_HASHES,nata_hashes=NATA_HASHES,source_commit=SOURCE_COMMIT,nata_commit=NATA_COMMIT,
        independent_partitions=checks,derivatives=derivatives,accepted=rows,rejected=reject)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("source",type=Path);p.add_argument("partitions",type=Path)
    p.add_argument("--compiler",default="gfortran");p.add_argument("--compiler-arg",action="append",default=[])
    p.add_argument("--cc",default="gcc");p.add_argument("--output",required=True,type=Path)
    a=p.parse_args()
    report=run(a.source,a.partitions,a.compiler,a.compiler_arg,a.cc)
    a.output.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
