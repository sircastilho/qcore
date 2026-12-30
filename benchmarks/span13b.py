"""Separate denser sampling from a longer scan and keep a fixed correlation length."""
import json
from pathlib import Path
import numpy as np
from benchmarks.calibration13b import SIGMA


def run():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    out=Path("results/task_13B")
    folder=Path("figures/task_13B")
    folder.mkdir(exist_ok=True,parents=True)
    length=-.025/np.log(.8)
    samples=[]
    for n in (9,17,33,65,129):
        x=np.linspace(0,.2,n)
        w=(x.mean()-x)/np.sum((x-x.mean())**2)
        covariance=SIGMA**2*np.exp(-abs(x[:,None]-x)/length)
        a=float(np.sqrt(w@covariance@w))
        b=float(SIGMA*np.linalg.norm(w))
        assert abs(b-SIGMA*np.sqrt(12*(n-1)/(n*(n+1)))/.2)<1e-12
        samples.append(dict(n=n,span_nm=.2,independent=b,correlated=a))
    (out/"span.json").write_text(json.dumps(dict(length_nm=length,samples=samples),indent=2))
    cases=json.loads((out/"curvature.json").read_text())["cases"]
    fig,axes=plt.subplots(1,2,figsize=(9,3.3),layout="constrained")
    for name in ("independent","correlated"):
        axes[0].plot([r["n"] for r in samples],[r[name] for r in samples],"o-",label=name.capitalize())
    axes[0].set(xlabel="Samples over 0.20 nm",ylabel="Slope SD (inverse nm)")
    for q,color in [(1.,"#116d71"),(4.,"#bb5523")]:
        c=[r for r in cases if r["excess_eV"]==q]
        axes[1].plot([r["width_nm"][0] for r in c],[r["exact_fit"]["beta_per_nm"] for r in c],"o-",color=color,label=f"{q:g} eV excess")
        axes[1].axhline(c[0]["bare_beta_per_nm"],color=color,ls="--")
    axes[1].set(xlabel="Window start (nm)",ylabel="Fitted slope magnitude (inverse nm)")
    for ax in axes:
        ax.legend(frameon=False,fontsize=8)
        ax.spines[["right","top"]].set_visible(False)
    for ext in ("pdf","svg"):
        fig.savefig(folder/f"span.{ext}")
    plt.close(fig)
    print(samples)


if __name__=="__main__":
    run()
