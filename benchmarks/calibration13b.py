"""Synthetic axial calibration and noise sensitivity, not a fit to observations."""
import json
from pathlib import Path
import numpy as np
from benchmarks.identifiability13 import fit

PITCH=.025
SIGMA=.05
BETA=10.
N=30000
SEED=1313


def fit_positive(index,signal,pitch_nm):
    y=np.asarray(signal)
    if y.dtype.kind not in "iuf" or not np.isfinite(y).all() or np.any(y<=0):
        raise ValueError("Expected finite positive signal, no clipping or log floor")
    return fit(index,np.log(y.astype(float)),pitch_nm=pitch_nm)


def uncertainty(n,rho):
    if type(n) is not int or n<2 or type(rho) not in (int,float) or not 0<=rho<=1:
        raise ValueError("Expected at least two positions and 0 <= rho <= 1")
    x=np.arange(n)*PITCH
    design=np.column_stack((np.ones(n),x))
    weights=-np.linalg.pinv(design)[1]
    cov=SIGMA**2*rho**np.abs(np.subtract.outer(np.arange(n),np.arange(n)))
    var=0. if rho==1 else float(weights@cov@weights)
    # Independent, equally likely shared calibration factors per scan.
    inv=1/np.array([.95,1.05])
    return dict(noise_variance=var,mean=BETA*inv.mean(),
                scale_variance=BETA**2*inv.var(),total_variance=var*np.mean(inv**2)+BETA**2*inv.var())


def run():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    rng=np.random.default_rng(SEED)
    rows=[]
    for n in (9,17,33):
        i=np.arange(n)
        x=i*PITCH
        for rho in (0.,.8,1.):
            noise=rng.normal(0,SIGMA,(N,n))
            for j in range(1,n):
                noise[:,j]=rho*noise[:,j-1]+np.sqrt(1-rho*rho)*noise[:,j]
            y=1-BETA*x+noise
            slope=-np.linalg.lstsq(np.column_stack((np.ones(n),x)),y.T,rcond=None)[0][1]
            scale=rng.choice([.95,1.05],size=N)
            estimate=slope/scale
            for j in (0,N//2,N-1):
                check=fit_positive(i,np.exp(y[j]),PITCH*scale[j])
                np.testing.assert_allclose(check["beta_per_nm"],estimate[j],atol=1e-12,rtol=0)
            ref=uncertainty(n,rho)
            assert abs(estimate.mean()-ref["mean"])<6*np.sqrt(ref["total_variance"]/N)
            np.testing.assert_allclose(estimate.var(),ref["total_variance"],rtol=.04)
            np.testing.assert_allclose(slope.var(),ref["noise_variance"],rtol=.04,atol=1e-24)
            rows.append(dict(n=n,rho=rho,**ref,mc_mean=estimate.mean(),mc_variance=estimate.var(),
                             mc_noise_variance=slope.var()))
    out=Path("results/task_13B")
    out.mkdir(exist_ok=True,parents=True)
    (out/"calibration.json").write_text(json.dumps(dict(seed=SEED,n_scans=N,step_nm=PITCH,
        beta_per_nm=BETA,sigma_log=SIGMA,scale=[.95,1.05],cases=rows),indent=2,allow_nan=False))
    folder=Path("figures/task_13B")
    folder.mkdir(exist_ok=True,parents=True)
    fig,axs=plt.subplots(1,2,figsize=(9,3.5),layout="constrained",sharey=True)
    for ax,field,mc,title in zip(axs,["noise_variance","total_variance"],
            ["mc_noise_variance","mc_variance"],["Known axial step","Shared ±5% step error"]):
        for k,(rho,c) in enumerate(zip([0.,.8,1.],["#126a97","#af5620","#16816a"])):
            subset=rows[k::3]
            ax.plot([9,17,33],[np.sqrt(r[field]) for r in subset],color=c,label=f"ρ = {rho:g}")
            ax.scatter([9,17,33],[np.sqrt(r[mc]) for r in subset],color=c,marker="x")
        ax.set(title=title,xlabel="Samples per scan",xticks=[9,17,33])
        ax.spines[["right","top"]].set_visible(False)
    axs[0].set_ylabel("Slope SD (inverse nm)")
    axs[0].legend(frameon=False)
    for ext in ("svg","pdf"):
        fig.savefig(folder/f"uncertainty.{ext}")
    plt.close(fig)
    for r in rows:
        print(r["n"],r["rho"],np.sqrt(r["noise_variance"]),np.sqrt(r["total_variance"]))


if __name__=="__main__":
    run()
