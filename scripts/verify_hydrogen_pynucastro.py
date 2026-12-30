"""Optional independent pynucastro 3.2.0 same-source numerical audit."""
import hashlib
import json
from pathlib import Path
import sys
from collections import Counter

import numpy as np
import pynucastro as p
from stel_evo import hydrogen as h


def run():
    if p.__version__!="3.2.0":
        raise RuntimeError("pynucastro 3.2.0 required")
    path=Path(p.__file__).parent/"data"/"reaclib_default2_20250330"
    digest=hashlib.sha256(path.read_bytes()).hexdigest()
    if digest!=h._DATA["rate_sha256"]:
        raise RuntimeError("source data mismatch")
    lib=p.ReacLibLibrary(libfile=str(path))
    select=[]
    for spec in h._DATA["reactions"]:
        weak={"none":"","capture":"electron_capture","beta_plus":"beta_pos"}[spec["weak"]]
        matches=[r for r in lib.get_rates()
                 if Counter(str(n).lower() for n in r.reactants)==Counter(spec["reactants"])
                 and Counter(str(n).lower() for n in r.products)==Counter(spec["products"])
                 and r.weak_type==weak]
        if len(matches)!=1:
            raise RuntimeError(f"expected unique {spec['id']} {weak}, found {matches}")
        select.append(matches[0])
    network=p.RateCollection(rates=select,do_screening=False)
    mixes=[{"p":.70,"he4":.28,"c12":.003,"n14":.001,"o16":.016},
           {"he4":.98,"c12":.02},{"p":.70,"he4":.30}]
    mixes.append({**{n:1e-8 for n in h.SPECIES if n not in mixes[0]},
                  **{**mixes[0],"p":.70-(len(h.SPECIES)-len(mixes[0]))*1e-8}})
    errors={"rate":0.,"flux":0.,"rhs":0.}
    for t in [5e6,1.5e7,2.5e7,4e7]:
        source=np.array([r.eval(t) for r in select])
        errors["rate"]=max(errors["rate"],float(np.max(abs(h.coefficients(t)-source)/np.maximum(abs(source),1e-300))))
        for rho in (1,100,200):
            for mix in mixes:
                a=h.Abundances.from_mass_fractions(mix)
                comp=p.Composition(network.unique_nuclei)
                for n,v in zip(h.SPECIES,a.X):comp.set_nuc(n,v)
                state=p.ThermoState(rho=rho,T=t,comp=comp)
                f=network.evaluate_rates(state)
                yd=network.evaluate_ydots(state)
                fp=np.array([f[r] for r in select])
                yp=np.array([yd[p.Nucleus(n)] for n in h.SPECIES])
                actual=h.evaluate(rho,t,a,screening="none")
                errors["flux"]=max(errors["flux"],float(np.max(abs(actual.flux-fp)/np.maximum(abs(fp),1e-40))))
                errors["rhs"]=max(errors["rhs"],float(np.max(abs(actual.dydt-yp)/np.maximum(abs(yp),1e-40))))
    assert errors["rate"]<=1e-6 and errors["flux"]<=1e-5 and errors["rhs"]<=1e-5,errors
    return {"version":p.__version__,"rate_sha256":digest,"cases":48,
            "max_scaled_relative_errors":errors,"reaction_names":[r.fname for r in select],
            "scope":"same-source unscreened numerical evaluation, not physical rates validation"}


if __name__=="__main__":
    print(json.dumps(run(),indent=2))
