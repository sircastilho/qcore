"""Synthetic source-unit and inversion support audit near the ceiling."""
from decimal import Decimal as D, localcontext
import json
from pathlib import Path
import tempfile
import numpy as np
from benchmarks.stm_example import META, OPTIONS
from qcore_maps import load_map
from qcore_stm import rate_map

UNITS = {"S":"1","uS":"1e-6","nS":"1e-9"}
DETUNINGS = (0.,.01,.1,.35,1.,-.35)


def limit(unit, detuning):
    with localcontext() as ctx:
        ctx.prec = 100
        a, d = D.from_float(.24), D.from_float(float(detuning))
        quantum = 2*D("1.602176634e-19")**2/D("6.62607015e-34")
        return 2*a*quantum/(a+(a*a+4*d*d).sqrt())/D(UNITS[unit])


def grid(unit, detuning):
    center = float(limit(unit,detuning))
    return (center + np.arange(-16,18)*np.spacing(center)).reshape(2,17)


def audit(unit, d):
    from benchmarks.oracle13h import allowed
    values = grid(unit,d)
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder)/"signal.csv"
        np.savetxt(path,values,delimiter=",",fmt="%.17g")
        src = load_map(path,dict(META,unit=unit,acquisition_id="synthetic13H"))
        np.testing.assert_array_equal(src.values,values)
        low, high = [rate_map(src,selection=src.valid,branch=b,
                              **dict(OPTIONS,detuning_ev=d)) for b in ("small","large")]
    np.testing.assert_array_equal(low.admissible,high.admissible)
    for result in (low, high):
        np.testing.assert_array_equal(result.conductance_S, values*float(UNITS[unit]))
    rows = []
    for i,x in enumerate(values.flat):
        si = float(x)*float(UNITS[unit])
        source = D.from_float(float(x)) <= limit(unit,d)
        scaled = D.from_float(si) <= limit("S",d)
        assert source == allowed(float(x),unit,d) and scaled == allowed(si,"S",d)
        solver = bool(low.admissible.flat[i])
        merged = solver and bool(low.inferred_width_eV.flat[i] == high.inferred_width_eV.flat[i])
        rows.append(dict(unit=unit,detuning_eV=d,step=i-16,source_hex=float(x).hex(),
                         si_hex=si.hex(),source=source,scaled=scaled,solver=solver,
                         conversion_flip=source!=scaled,solver_difference=solver!=scaled,
                         merged_interior=merged and scaled))
    return rows


if __name__ == "__main__":
    rows = [r for unit in UNITS for d in DETUNINGS for r in audit(unit,d)]
    Path("results/task_13H/support.json").write_text(json.dumps(rows,indent=2))
    for unit in UNITS:
        print(unit,[sum(r[k] for r in rows if r["unit"]==unit)
                    for k in ("conversion_flip","solver_difference","merged_interior")])
