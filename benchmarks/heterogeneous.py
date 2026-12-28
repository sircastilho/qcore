"""TASK 08A. Columns are synthetic domains A, B and C."""
from pathlib import Path
import json
import numpy as np
from scipy.optimize import brentq
from benchmarks.stm_example import META, OPTIONS
from qcore_maps import load_map
from qcore_stm import rate_map

OUT = Path("results/task_08A")
CASES = dict(uniform={}, nuclear=dict(lambda_ev=.8), contact=dict(tip_ev=.6),
             transfer=dict(transfer_scale=.2), combined=dict(lambda_ev=.8,tip_ev=.6,transfer_scale=.2))


def scenario(**changes):
    source = load_map(OUT/"control.csv",dict(META,acquisition_id="synthetic08A"))
    params = dict(OPTIONS,assumption="Synthetic flat spectrum. Explicit local contact and transfer.")
    for key, value in changes.items():
        field = np.full(source.values.shape,OPTIONS[key],dtype=float)
        field[:,2] = value
        params[key] = field
    result = rate_map(source,selection=source.valid,branch="small",**params)
    if not result.admissible.all():
        raise ValueError("Incomplete synthetic control")
    return result


def medians(**changes):
    return np.median(scenario(**changes).reduction_per_s,axis=0)


def run():
    summary = {}
    for name, changes in CASES.items():
        data = scenario(**changes)
        data.export(OUT/f"{name}.npz")
        summary[name] = np.median(data.reduction_per_s,axis=0).tolist()
    def difference(lam):
        a, _, c = medians(lambda_ev=lam)
        return c-a
    summary["lambda_cross_ev"] = brentq(difference,.6,.8,xtol=1e-11)
    a,_,c = summary["uniform"]
    summary["transfer_cross"] = a/c
    (OUT/"summary.json").write_text(json.dumps(summary,indent=2))
    return summary


def plot():
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm
    fig, axes = plt.subplots(1,5,figsize=(10,2.9),layout="constrained")
    for ax,(title, changes) in zip(axes, CASES.items()):
        values = scenario(**changes).reduction_per_s/1e6
        im = ax.imshow(values,norm=LogNorm(.5,80),cmap="viridis")
        ax.set(xticks=range(3),xticklabels=list("ABC"),yticks=[],title=title.title())
        for idx, v in np.ndenumerate(values):
            ax.text(*idx[::-1],f"{v:.2g}",ha="center",va="center",color="white" if v<10 else "black")
    fig.colorbar(im,ax=axes,label="Reduction rate (million / s)")
    fig.suptitle("Synthetic domains | Only C changes | 300 K")
    for ext in ("pdf","svg"):
        fig.savefig(OUT/f"maps.{ext}")
    return fig


if __name__ == "__main__":
    print(run())
    plot()
