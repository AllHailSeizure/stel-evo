"""Verify an external OPAL source against independent SciPy interpolation."""
import argparse
import json

import numpy as np
from scipy.interpolate import RegularGridInterpolator

from stel_evo.opal_opacity import GS98Composition, OpalGS98, SOURCE_SHA256


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("source")
    args = parser.parse_args()
    model = OpalGS98(args.source)
    axes, grid = model._axes, model._grid
    reference = RegularGridInterpolator(axes, grid, bounds_error=True)
    rng = np.random.default_rng(9341)
    errors, derivative_errors = [], []
    count = missing = 0
    for i in range(len(axes[0])-1):
        for j in range(len(axes[1])-1):
            for k in range(len(axes[2])-1):
                cell = (i,j,k)
                query = [a[n] + rng.uniform(.2,.8)*(a[n+1]-a[n])
                         for a,n in zip(axes,cell)]
                x,t,r = query
                c = GS98Composition(x, .98-x, .02)
                rho, temp = 10**(r+3*t-18), 10**t
                valid = np.all(np.isfinite(grid[i:i+2,j:j+2,k:k+2]))
                if not valid:
                    try:
                        model.evaluate(rho,temp,c)
                    except ValueError:
                        missing += 1
                    else:
                        raise AssertionError("missing cell accepted")
                    continue
                value = model.evaluate(rho,temp,c)
                expected = float(reference(query).item())
                errors.append(abs(np.log10(value.kappa_cgs)-expected))
                h=1e-6
                dr=float((reference([x,t,r+h])-reference([x,t,r-h])).item())/(2*h)
                dt=float((reference([x,t+h,r-3*h])-reference([x,t-h,r+3*h])).item())/(2*h)
                derivative_errors.append(max(abs(value.dlnkappa_dlnrho-dr),
                                             abs(value.dlnkappa_dlnT-dt)))
                count += 1
    result = {"source_sha256": SOURCE_SHA256, "shape": list(grid.shape),
              "finite_cells_checked": count, "missing_cells_rejected": missing,
              "missing_nodes": int(np.sum(~np.isfinite(grid))),
              "max_abs_log10_kappa_error": max(errors),
              "max_abs_log_derivative_error": max(derivative_errors)}
    print(json.dumps(result, indent=2))
    if max(errors) > 1e-12 or max(derivative_errors) > 1e-5:
        raise SystemExit("interpolation verification failed")


if __name__ == "__main__":
    main()
