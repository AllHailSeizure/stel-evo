"""Verify authored Be7 rate grid from a separately installed wheel.

Run outside checkout with a saved VizieR TSV; optional pinned MESA 26.4.1 HDF5
data independently cross-checks every grid cell (h5py required only here).
No external data are committed. This is coefficient/table verification, not
a full stellar-evolution or observational validation.
"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import RegularGridInterpolator

from stel_evo.be7_capture import Be7CaptureTable
from stel_evo.hydrogen import Abundances, REACTIONS, SPECIES, coefficients, evaluate, burn

MESA_H5_SHA256="d7a4c9e995eda50a568be968a5b3fa953711e09f695b12c71370d07b1f40b5ef"


def verify(path, mesa=None):
    table=Be7CaptureTable(path)
    # Separate parser and SciPy interpolation, not production loader arrays.
    rows=np.array([tuple(map(float,x.split()[1:])) for x in path.read_text().splitlines()
                   if len(x.split())==4 and x.split()[0].isdigit()])
    d,t=np.unique(rows[:,0]),np.unique(rows[:,1])
    v=np.empty((len(t),len(d)))
    for ld,lt,lr in rows:
        v[np.where(t==lt)[0][0],np.where(d==ld)[0][0]]=lr
    ref=RegularGridInterpolator((t,d),v,bounds_error=True)
    def oracle(T,D):
        return 10**float(ref((np.log10(T),np.log10(D))))
    node_error=max(abs(table.rate(10**ld,10**lt)/10**lr-1) for ld,lt,lr in rows)
    if node_error>1e-11:
        raise RuntimeError("table node verification failed")
    i=REACTIONS.index("be7ec")
    report={"canonical_sha256":table.sha256,"raw_sha256":hashlib.sha256(path.read_bytes()).hexdigest(),
            "nodes":len(rows),"max_node_relative_error":node_error,"cases":{}}
    for name,temps,densities in (
            ("solar",np.linspace(10e6,16e6,13),np.linspace(35,105,15)),
            ("hot_candidate",np.linspace(5e6,40e6,15),np.geomspace(.51,170,20))):
        values=[]
        for T in temps:
            for D in densities:
                r=oracle(T,D)
                old=coefficients(T)[i]*D
                new=table.rate(D,T)
                T6=T/1e6
                fit=D*5.9065e-9/T6**.5*(1-.013614*(T6-16)-.00092042*D*(1-.15334*(T6-16)))
                values.append([T,D,r,old,old/r-1,new/r-1,fit/r-1])
        a=np.array(values)
        report["cases"][name]={"count":len(a),"old_min_relative_error":float(a[:,4].min()),
                               "old_max_relative_error":float(a[:,4].max()),
                               "old_max_abs_row_T_D_reference_candidate_error":a[np.argmax(abs(a[:,4])),:5].tolist(),
                               "new_max_relative_error":float(np.max(abs(a[:,5])))}
        if name=="solar":
            report["cases"][name]["published_fit_minmax_relative"]=[float(a[:,6].min()),float(a[:,6].max())]
        if np.max(abs(a[:,5]))>1e-11:
            raise RuntimeError("independent interpolation discrepancy")
    # Independent one-species pure-capture ODE. Ye changes as Be decays:
    # 4/7 initially, 3/7 for Li7. Other network reactions unreachable.
    T,rho,dt=15e6,100.,1e7
    def rhs(_,y):
        return [-oracle(T,rho*(3+y[0])/7)*y[0]]
    reference=solve_ivp(rhs,(0,dt),[1.],method="DOP853",rtol=1e-11,atol=1e-13)
    if not reference.success:
        raise RuntimeError("independent capture ODE failed")
    mix=Abundances.from_mass_fractions({"be7":1.})
    b=burn(rho,T,mix,dt,screening="none",be7_capture=table)
    error=abs(b.abundances.X[SPECIES.index("be7")]/reference.y[0,-1]-1)
    initial=evaluate(rho,T,mix,screening="none",be7_capture=table)
    if error>1e-6 or b.max_baryon_drift>1e-10 or b.energy_residual>1e-5:
        raise RuntimeError("local burn verification failed")
    report["burn"]={"relative_abundance_error":error,"reference_final_be7_X":float(reference.y[0,-1]),
                    "final_be7_X":b.abundances.X[SPECIES.index("be7")],
                    "baryon_drift":b.max_baryon_drift,"energy_residual":b.energy_residual,
                    "initial_capture_rate_s_inv":float(initial.flux[i]*7)}
    if mesa is not None:
        import h5py
        sha=hashlib.sha256(mesa.read_bytes()).hexdigest()
        if sha!=MESA_H5_SHA256:
            raise ValueError("wrong pinned MESA HDF5 table")
        with h5py.File(mesa,"r") as f:
            t_err=float(np.max(abs(np.log10(f["T9s"][:])+9-t)))
            d_err=float(np.max(abs(f["lYeRhos"][:]-d)))
            rate_err=float(np.max(abs(f["lcapture"][:].T-v)))
            neutrino=np.power(10.,f["lneutrino"][:]-f["lcapture"][:])
            if max(t_err,d_err,rate_err)>1e-12:
                raise RuntimeError("MESA table grid differs")
        report["mesa_grid_parity"]={"source_sha256":sha,"log_T_axis_max_abs":t_err,
                                    "log_density_axis_max_abs":d_err,"log_rate_max_abs":rate_err,
                                    "neutrino_MeV_minmax":[float(neutrino.min()),float(neutrino.max())]}
    return report


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--table",type=Path,required=True)
    p.add_argument("--mesa-h5",type=Path)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    result=verify(a.table,a.mesa_h5)
    text=json.dumps(result,indent=2)+"\n"
    a.output.write_text(text,encoding="utf-8")
    print(text)
