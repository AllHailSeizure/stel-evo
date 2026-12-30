"""Independent external-table audit; no raw opacity tables are redistributed."""
import argparse
import json
import math

import numpy as np
from scipy.interpolate import RegularGridInterpolator

from stel_evo.lowt_opacity import BlendedGS98, FERGUSON_SHA256
from stel_evo.opal_opacity import GS98Composition


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("low_directory")
    parser.add_argument("opal_path")
    args = parser.parse_args()
    model = BlendedGS98(args.low_directory, args.opal_path)
    low = RegularGridInterpolator(model.low._axes, model.low._grid, bounds_error=True)
    high = RegularGridInterpolator(model.high._axes, model.high._grid, bounds_error=True)
    rng = np.random.default_rng(9352)
    x,t,r = model.low._axes
    error, derivative, rejected, overlap, differences = [], [], 0, 0, []
    def reference(q):
        a,b,c = q
        if b <= 3.8:
            return float(low(q).item())
        if b >= 3.88:
            return float(high(q).item())
        u = (b-3.8)/.08
        # Bernstein polynomial form, independently from production code.
        w = 10*u**3*(1-u)**2 + 5*u**4*(1-u) + u**5
        return (1-w)*float(low(q).item())+w*float(high(q).item())
    queries = []
    # One interior point from every low-T cell, for low source parity.
    for i in range(len(x)-1):
        for j in range(len(t)-1):
            for k in range(len(r)-1):
                queries.append([a[n]+rng.uniform(.2,.8)*(a[n+1]-a[n])
                                for a,n in zip((x,t,r),(i,j,k))])
    # Independent frozen blend points; preserve unsupported high-source holes.
    queries += [[rng.uniform(x[0],x[-1]),rng.uniform(3.8,3.88),rng.uniform(r[0],r[-1])]
                for _ in range(3000)]
    for q in queries:
        a,b,c = q
        comp = GS98Composition(a,.98-a,.02)
        rho,temp = 10**(c+3*b-18),10**b
        expected = reference(q)
        try:
            got = model.evaluate(rho,temp,comp)
        except ValueError:
            if math.isfinite(expected):
                raise
            rejected += 1
            continue
        if not math.isfinite(expected):
            raise AssertionError("invalid source cell accepted")
        error.append(abs(math.log10(got.kappa_cgs)-expected))
        h=1e-7
        dr=(reference([a,b,c+h])-reference([a,b,c-h]))/(2*h)
        dt=(reference([a,b+h,c-3*h])-reference([a,b-h,c+3*h]))/(2*h)
        if math.isfinite(dr) and math.isfinite(dt):
            derivative.append(max(abs(dr-got.dlnkappa_dlnrho),abs(dt-got.dlnkappa_dlnT)))
        if 3.8 < b < 3.88:
            overlap += 1
            differences.append(float(high(q).item()-low(q).item()))
    print(json.dumps({
        "low_member_sha256": FERGUSON_SHA256, "queries": len(queries),
        "accepted": len(error), "rejected": rejected, "overlap_accepted": overlap,
        "derivative_checks": len(derivative), "max_log10_kappa_error": max(error),
        "max_derivative_error": max(derivative),
        "min_overlap_source_delta": min(differences), "max_overlap_source_delta": max(differences),
    }, indent=2))
    if max(error)>1e-12 or max(derivative)>1e-5:
        raise SystemExit("verification failed")
    # Explicitly verify all 13,608 low-source cells (not a stellar model).
    source_err=[]
    for i in range(len(x)-1):
        for j in range(len(t)-1):
            for k in range(len(r)-1):
                q = [a[n]+.37*(a[n+1]-a[n]) for a,n in zip((x,t,r),(i,j,k))]
                a,b,c=q
                value=model.low.evaluate(10**(c+3*b-18),10**b,GS98Composition(a,.98-a,.02))
                source_err.append(abs(math.log10(value.kappa_cgs)-float(low(q).item())))
    print(json.dumps({"low_cells":len(source_err),"low_max_log10_kappa_error":max(source_err)}))
    if max(source_err)>1e-12:
        raise SystemExit("low source failed")


if __name__ == "__main__":
    main()
