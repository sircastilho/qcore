"""Synthetic domain crossings. Vary only one input at a time."""
import json
import tempfile
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
from benchmarks.stm_example import META,OPTIONS
from qcore_maps import load_map
from qcore_stm import rate_map

OUT=Path("results/task_13D")
BASE=np.array([[3.4,8.4,11.9],[3.5,8.5,12.],[3.6,8.6,12.1]])


def evaluate(arm,x):
    if arm not in ("scale","signal") or type(x) not in (int,float) or not 0<=x<=2:
        raise ValueError("Require one scenario arm and log perturbation in [0,2]")
    g=BASE.copy()
    scale=np.ones_like(g)
    (scale if arm=="scale" else g)[:,2]*=np.exp(-x)
    with tempfile.TemporaryDirectory() as folder:
        path=Path(folder)/"map.csv"
        np.savetxt(path,g,delimiter=",",fmt="%.17g")
        source=load_map(path,dict(META,acquisition_id="synthetic13D"))
        np.testing.assert_array_equal(source.values,g)
        params=dict(OPTIONS,transfer_scale=scale,assumption=f"Synthetic {arm} only, log perturbation {x}")
        r=rate_map(source,selection=source.valid,branch="small",**params)
    assert r.admissible.all()
    np.testing.assert_allclose(r.reduction_per_s,r.oxidation_per_s,rtol=1e-9,atol=0)
    return dict(x=x,arm=arm,sha256=source.sha256,conductance_nS=g.tolist(),scale=scale.tolist(),
                widths_eV=r.inferred_width_eV.tolist(),median=np.median(r.reduction_per_s,axis=0).tolist(),
                reduction=r.reduction_per_s.tolist(),oxidation=r.oxidation_per_s.tolist())


def run():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from functools import lru_cache
    sample=lru_cache(None)(evaluate)
    ref=sample("scale",0.)
    roots=[]
    grid=np.linspace(0,1.6,81)
    fig,axes=plt.subplots(1,2,figsize=(9,3.4),layout="constrained")
    curves={}
    for arm in ("scale","signal"):
        for j in (0,1):
            def difference(x):
                m=sample(arm,float(x))["median"]
                return np.log(m[2]/m[j])
            x=float(brentq(difference,0,2,xtol=1e-14))
            checks=[sample(arm,x+delta) for delta in (-.01,0,.01)]
            assert difference(x-.01)>0>difference(x+.01) and abs(difference(x))<1e-12
            for case in checks:
                np.testing.assert_allclose(case["median"][:2],ref["median"][:2],rtol=1e-13)
            roots.append(dict(domain="AB"[j],arm=arm,x=x,checks=checks))
            print(arm,j,x)
        curves[arm]=np.array([sample(arm,float(t))["median"] for t in grid])
    axes[0].plot(grid,curves["signal"][:,2]/1e6,color="#1a7280",label="C signal arm")
    for j,c in enumerate(["#b94d18","#3e4670"]):
        axes[0].axhline(ref["median"][j]/1e6,color=c,ls="--",label="AB"[j]+" baseline")
    axes[0].set_ylabel("Median reduction rate (million / s)")
    axes[0].legend(frameon=False,fontsize=8)
    ppm=(curves["scale"][:,2]/curves["signal"][:,2]-1)*1e6
    axes[1].plot(grid,ppm,color="#1a7280")
    axes[1].set_ylabel("Scale / signal rate excess (ppm)")
    for ax in axes:
        ax.set_xlabel("Dimensionless log perturbation")
        ax.spines[["right","top"]].set_visible(False)
    folder=Path("figures/task_13D")
    folder.mkdir(exist_ok=True,parents=True)
    for ext in ("pdf","svg"):
        fig.savefig(folder/f"crossing.{ext}")
    plt.close(fig)
    OUT.mkdir(exist_ok=True,parents=True)
    (OUT/"crossing.json").write_text(json.dumps(dict(parameters=OPTIONS,branch="small",reference=ref,
        roots=roots,x=grid.tolist(),ppm=ppm.tolist(),curves={k:v.tolist() for k,v in curves.items()}),
        indent=2,allow_nan=False))


if __name__=="__main__":
    run()
