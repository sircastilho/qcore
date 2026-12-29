"""No injected truth in the search bank. Report every trial, including failures."""
import json
from pathlib import Path
import numpy as np
from benchmarks.validation11 import XYZ,raster,make_map,ROT,RC
from qcore_orientation import search


def run(refine=False):
    Path("results/task_11").mkdir(parents=True,exist_ok=True)
    source=make_map(raster(XYZ,ROT[1]))
    trials=[]
    for seed in (11,12,13):
        for count in (128,1024):
            result=search(source,XYZ,threshold=.5,seed=seed,samples=count,refine=refine)
            p=result["poses"][0]
            cos=(np.trace(np.array(p["rotation"])@ROT[1].T)-1)/2
            trials.append(dict(seed=seed,count=count,peak=p["iou"],rc=p["center_rc"],
                               displacement_px=float(np.linalg.norm(RC-p["center_rc"])),
                               angle_deg=float(np.rad2deg(np.arccos(np.clip(cos,-1,1))))))
    Path("results/task_11/refined.json" if refine else "results/task_11/blind.json").write_text(json.dumps(trials,indent=2))
    return trials


if __name__=="__main__":
    for trial in run()+run(True):
        print(trial)
