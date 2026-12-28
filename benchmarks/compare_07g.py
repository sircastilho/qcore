"""Historical EA18 diagnostic only. No experimental or production pathway."""
import csv
from pathlib import Path
import numpy as np
from benchmarks.stm_example import META, OPTIONS
from qcore_maps import load_map
from qcore_stm import H, KB, E, rate_map

OUT = Path("results/task_07G")


def compare():
    source = load_map(OUT/"control.csv", dict(META, acquisition_id="synthetic07G"))
    tip = OPTIONS["tip_ev"]
    for lam in (.4, .6, .8):
        rates = rate_map(source, selection=source.valid, branch="small",
                         **(OPTIONS | {"lambda_ev": lam}))
        assert rates.admissible.all()
        b = rates.inferred_width_eV
        w = tip + b
        peak = 4*tip*b/w**2
        denominator = OPTIONS["detuning_ev"]**2 + w**2/4
        u = np.sqrt(peak/4 * rates.conductance_S/(2*E/H) * denominator)
        kt = KB*OPTIONS["temperature_k"]
        phi = np.exp(-lam/(4*kt))/np.sqrt(4*np.pi*lam*kt)
        matched = rates.reduction_per_s*u/b
        for rho in (.5, 1., 2.):
            historical = u*phi*2*np.pi/(H*rho)
            for i in np.ndindex(b.shape):
                yield dict(row=i[0],col=i[1],g_ns=source.values[i],lambda_ev=lam,
                           rho_per_ev=rho,weak_ev=b[i],effective_ev=u[i],
                           ea18_per_s=historical[i],mhc_matched_per_s=matched[i],
                           mhc_contact_per_s=rates.reduction_per_s[i],
                           delta_per_s=historical[i]-matched[i],
                           relative_delta=historical[i]/matched[i]-1)


def run():
    rows = list(compare())
    with (OUT/"comparison.csv").open("w",newline="") as f:
        writer = csv.DictWriter(f,fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    return rows


if __name__ == "__main__":
    run()
