"""Conditional Gaussian slope intervals for synthetic axial scans with known log noise."""
import json
from pathlib import Path
from statistics import NormalDist
import numpy as np

N=17
X=np.arange(N)*.025
SIGMA=.05
BETA=10.
Z=NormalDist().inv_cdf(.975)
OUT=Path("results/task_13C")


def covariance(r):
    if type(r) not in (int,float) or not 0<=r<=1:
        raise ValueError("Require a finite AR correlation between zero and one")
    return SIGMA**2*r**abs(np.subtract.outer(np.arange(N),np.arange(N)))


def estimator(assumed,free):
    cov=covariance(assumed)
    if assumed==1 or type(free) is not bool:
        raise ValueError("Use a separate common-mode solution or a Boolean intercept flag")
    design=np.column_stack((np.ones(N),-X)) if free else -X[:,None]
    L=np.linalg.cholesky(cov)
    q,r=np.linalg.qr(np.linalg.solve(L,design))
    w=np.linalg.solve(L.T,np.linalg.solve(r,q.T).T).T[-1]
    return w,float(np.linalg.norm(w@L))


def coverage(half,bias,sd):
    if sd==0:
        return float(abs(bias)<=half)
    normal=NormalDist()
    return normal.cdf((half-bias)/sd)-normal.cdf((-half-bias)/sd)


def run():
    seed=13130
    n=50000
    rng=np.random.default_rng(seed)
    rows=[]
    for real in (0.,.8,1.):
        errors=rng.normal(0,SIGMA,(n,N))
        for i in range(1,N):
            errors[:,i]=real*errors[:,i-1]+np.sqrt(1-real**2)*errors[:,i]
        y=1-BETA*X+errors
        for assumed in (0.,.8):
            for fixed in (None,1.,.95):
                w,se=estimator(assumed,fixed is None)
                noise=0. if real==1 and fixed is None else float(np.sqrt(w@covariance(real)@w))
                offset=0. if fixed is None else (1-fixed)*w.sum()
                b=(y-(fixed or 0))@w
                for scale in (.95,1.,1.05):
                    # Reported step equals true step times scale.
                    center=b/scale
                    half=Z*se/scale
                    bias=float((BETA+offset)/scale-BETA)
                    predicted=coverage(half,bias,noise/scale)
                    empirical=float(np.mean(abs(center-BETA)<=half))
                    assert abs(predicted-empirical)<6*np.sqrt(predicted*(1-predicted)/n)+2/n
                    # Envelope over all possible step factors in [.95,1.05].
                    lo=np.minimum(.95*(center-half),1.05*(center-half))
                    hi=np.maximum(.95*(center+half),1.05*(center+half))
                    bounded=float(np.mean((lo<=BETA)&(hi>=BETA)))
                    assert bounded>=empirical
                    rows.append(dict(real=real,assumed=assumed,intercept=fixed,scale=scale,
                                     reported_sd=se/scale,actual_sd=noise/scale,bias=bias,
                                     predicted=predicted,empirical=empirical,envelope=bounded))
    OUT.mkdir(exist_ok=True,parents=True)
    (OUT/"coverage.json").write_text(json.dumps(dict(seed=seed,scans_per_noise=n,
        step_nm=.025,log_sigma=SIGMA,beta=BETA,z=Z,rows=rows),indent=2,allow_nan=False))
    print("maximum sampling deviation",max(abs(r["predicted"]-r["empirical"]) for r in rows))
    for r in rows:
        if r["real"]==.8 and (r["scale"]==1 or r["intercept"] is None):
            print(r["assumed"],r["intercept"],r["scale"],*(round(r[k],5) for k in ("reported_sd","actual_sd","bias","predicted","empirical","envelope")))
    plot(rows)


def plot(rows):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,axes=plt.subplots(1,2,figsize=(9,3.5),layout="constrained",sharey=True)
    for assumption,ax in zip((0.,.8),axes):
        for fixed,c,label in [(None,"#116d71","Free"),(1.,"#24508a","Fixed at 1"),(.95,"#bb5523","Fixed at 0.95")]:
            cases=[r for r in rows if r["real"]==.8 and r["assumed"]==assumption and r["intercept"]==fixed]
            xx=np.linspace(.95,1.05,201)
            r=cases[1]
            yy=[100*coverage(Z*r["reported_sd"],r["bias"]+BETA*(1-x),r["actual_sd"]) for x in xx]
            ax.plot(xx,yy,color=c,label=label)
            ax.scatter([v["scale"] for v in cases],[100*v["empirical"] for v in cases],color=c,s=18)
        ax.axhline(95,color="#666666",ls="--",lw=.8)
        ax.set(xlabel="Reported step / true step",title=f"Assumed correlation {assumption:g}",ylim=(0,104),xticks=[.95,1,1.05])
        ax.spines[["right","top"]].set_visible(False)
    axes[0].set_ylabel("Coverage (%)")
    axes[1].legend(frameon=False,fontsize=8)
    folder=Path("figures/task_13C")
    folder.mkdir(exist_ok=True,parents=True)
    for ext in ("svg","pdf"):
        fig.savefig(folder/f"coverage.{ext}")
    plt.close(fig)


if __name__=="__main__":
    run()
