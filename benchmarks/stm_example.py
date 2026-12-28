"""Synthetic linear conductance scenario. Run with python -m benchmarks.stm_example."""
import json
from pathlib import Path
import numpy as np
from qcore_maps import load_map
from qcore_stm import rate_map, resistance_ohm

OPTIONS = dict(tip_ev=.24, detuning_ev=.35, lambda_ev=.60, redox_minus_mu_ev=0.,
               temperature_k=300., transfer_scale=1., assumption="Synthetic flat spectrum, unit transfer")
META = dict(acquisition_id="synthetic07E", observable="linear_conductance", unit="nS",
            stage="synthetic", history=[], spatial_unit="px", origin_xy=[0,0],
            column_step_xy=[1,0], row_step_xy=[0,-1])


def run():
    out = Path("results/task_07E")
    src = load_map(out/"synthetic.csv", META)
    result = {"resistance_ohm": resistance_ohm(12e-9)}
    for branch in ("small","large"):
        r = rate_map(src, selection=[[True,False],[True,True]], branch=branch, **OPTIONS)
        r.export(out/(branch+".npz"))
        result[branch] = dict(width_ev=r.inferred_width_eV[0,0], reduction=r.reduction_per_s[0,0],
                              oxidation=r.oxidation_per_s[0,0], points=len(r.parameters["energy_grid_eV"]))
    (out/"summary.json").write_text(json.dumps(result,indent=2))
    return result


if __name__ == "__main__":
    print(run())
