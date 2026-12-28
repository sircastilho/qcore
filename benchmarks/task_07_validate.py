"""Reproduce calibration and cross-frame checks without external datasets."""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from qcore_maps import load_map

ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/"benchmarks/synthetic/task_07"


def run():
    m=json.loads((DATA/"calibration.json").read_text())
    src=DATA/"signal.csv"
    a=load_map(src,m)
    # Alternate encoding of the same fixture, with both step directions reversed.
    b=load_map(src,dict(m,origin_xy=[180,-80],column_step_xy=[-20,-10],
                       row_step_xy=[-10,30],spatial_unit="angstrom"))
    rc=np.indices(a.values.shape).reshape(2,-1).T
    points=a.xy(rc)
    transformed=a.locate_in(b,rc)
    error=float(np.max(abs(transformed-([2,3]-rc))))
    assert error<1e-12
    result=dict(metadata=a.metadata,comparison_calibration=b.metadata,summary=a.summary(),
                max_inverse_error_px=float(np.max(abs(a.rc(points)-rc))),
                max_transfer_error_px=error,coordinates_nm=points.tolist(),comparison_rc=transformed.tolist())
    (ROOT/"results/task_07/calibration.json").write_text(json.dumps(result,indent=2)+"\n")
    fig,(l,r)=plt.subplots(1,2,figsize=(9,3.8),layout="constrained")
    for ax,physical in [(l,False),(r,True)]:
        corners=np.indices((4,5)).transpose(1,2,0)-.5
        uv=a.xy(corners) if physical else corners[...,::-1]
        ax.pcolormesh(*uv.transpose(2,0,1),a.values,cmap="Blues",vmin=-2,vmax=14,edgecolors="white")
        for pos,value in zip(points if physical else rc[:,::-1],a.values.flat):
            ax.text(*pos,str(int(value)),ha="center",va="center",color="white" if value>6 else "#132d48")
        ax.set_aspect("equal")
    l.invert_yaxis()
    l.set(xlabel="Column",ylabel="Row",xticks=range(4),yticks=range(3),title="Array indices")
    r.set(xlabel="x (nm)",ylabel="y (nm)",title="Calibrated pixel footprints")
    fig.suptitle("Synthetic signal (pA)   /   Identical samples in two coordinate systems")
    for fmt in ("pdf","svg"):
        fig.savefig(ROOT/f"figures/task_07/calibration.{fmt}")
    plt.close(fig)
    return result


if __name__=="__main__":
    print(run()["max_transfer_error_px"])
