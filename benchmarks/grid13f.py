"""Compare common and per-pixel energy grids for synthetic heterogeneous lambda."""
import json
from pathlib import Path
import numpy as np
from benchmarks.balance13e import HBAR
from benchmarks.stm_example import META, OPTIONS
from qcore_maps import load_map
from qcore_stm import rate_map

OUT = Path("results/task_13F")
LAM = np.array([[.02,.6],[2.,1e-15]])
MASK = np.array([[True,True],[True,False]])


def solve(branch, lam, mask):
    source = load_map(OUT/"synthetic.csv", dict(META, acquisition_id="synthetic13F"))
    result = rate_map(source, selection=mask, branch=branch,
                      **dict(OPTIONS, lambda_ev=lam, redox_minus_mu_ev=.1))
    np.testing.assert_array_equal(result.admissible,mask)
    rates = np.column_stack([result.reduction_per_s[mask], result.oxidation_per_s[mask]])
    assert np.all(np.isfinite(rates) & (rates > 0))
    return rates, result.inferred_width_eV[mask], len(result.parameters["energy_grid_eV"])


def compare(branch):
    from benchmarks.oracle13f import factors
    shared, widths, n = solve(branch,LAM,MASK)
    rows = []
    for i, lam in enumerate(LAM[MASK]):
        mask = np.zeros_like(MASK)
        mask.flat[i] = True
        single, w, m = solve(branch,float(lam),mask)
        np.testing.assert_array_equal(w,[widths[i]])
        ref = np.array(factors(lam,.1))
        rows.append(dict(branch=branch,lambda_eV=lam,shared_nodes=n,scalar_nodes=m,
                         width_eV=w[0],shared_per_s=shared[i].tolist(),scalar_per_s=single[0].tolist(),
                         reference=ref.tolist(),grid_error=(shared[i]/single[0]-1).tolist(),
                         oracle_error=(shared[i]*HBAR/w[0]/ref-1).tolist()))
    return rows


if __name__ == "__main__":
    rows = compare("small")+compare("large")
    (OUT/"comparison.json").write_text(json.dumps(rows,indent=2,allow_nan=False))
    for row in rows:
        print(row["branch"],row["lambda_eV"],row["shared_nodes"],row["scalar_nodes"],
              row["grid_error"],row["oracle_error"])
