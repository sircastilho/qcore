"""Conditional one-dimensional rectangular barriers in identical leads, synthetic only."""
from math import exp,expm1,fsum,hypot,isfinite,log,pi,sqrt
from numbers import Real
from pathlib import Path
import json
import numpy as np

MASS=9.1093837139e-31
PLANCK=6.62607015e-34
EV=1.602176634e-19
K0=2*pi*sqrt(2*MASS*EV)/PLANCK*1e-9


def positive(x,zero=False):
    if isinstance(x,bool) or not isinstance(x,Real) or not isfinite(x) or x<0 or (not zero and x==0):
        raise ValueError("Expected finite positive scalar or permitted zero width")
    return float(x)


def compare(layers,energy_ev=1.):
    """Layers are (width_nm, excess_eV) pairs. Excess means potential minus energy."""
    k=K0*sqrt(positive(energy_ev))
    m=np.eye(2)
    actions=[]
    scales=[]
    for width,excess in layers:
        kappa=K0*sqrt(positive(excess))
        x=kappa*positive(width,zero=True)
        if not isfinite(x):
            raise ValueError("Unrepresentable action")
        if not x:
            continue
        actions.append(x)
        # Propagate (psi, psi'/k), factoring exp(x) out of each layer.
        s=-.5*expm1(-2*x)
        c=1-s
        p=np.array([[c,s*(k/kappa)],[s*(kappa/k),c]])
        if not np.isfinite(p).all():
            raise ValueError("Unrepresentable layer")
        with np.errstate(over="raise",invalid="raise"):
            m=p@m
        scale=float(m.max())
        m/=scale
        scales.append(log(scale))
    action=fsum(actions)
    if not isfinite(2*action):
        raise ValueError("Unrepresentable log transmission")
    mismatch=hypot(m[0,0]-m[1,1],m[0,1]+m[1,0])/2
    log_t=0. if mismatch==0 else -float(np.logaddexp(0.,2*fsum([action,fsum(scales),log(mismatch)])))
    return dict(action=action,log_wkb_amplitude=-action,log_wkb_probability=-2*action,
                log_exact_probability=log_t,exact_probability=exp(log_t),wkb_probability=exp(-2*action))


def run():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    out=Path("results/task_13")
    figdir=Path("figures/task_13")
    for folder in (out,figdir):
        folder.mkdir(exist_ok=True,parents=True)
    cases={"empty":[],"zero":[(0.,1.)],"single":[(.5,1.)],"split":[(.2,1.),(.3,1.)],
           "double":[(.2,1.),(.3,4.)],"reverse":[(.3,4.),(.2,1.)],"thick":[(200.,1.)]}
    examples={k:dict(layers=v,**compare(v)) for k,v in cases.items()}
    x=np.linspace(0,1,201)
    fig,ax=plt.subplots(1,2,figsize=(9,3.5),layout="constrained")
    sweep={}
    for excess,color in [(1.,"#116d71"),(4.,"#bb5523")]:
        rows=[compare([(d,excess)]) for d in x]
        sweep[str(excess)]=rows
        exact=np.array([r["exact_probability"] for r in rows])
        wkb=np.array([r["wkb_probability"] for r in rows])
        ax[0].semilogy(x,exact,color=color,label=f"{excess:g} eV exact")
        ax[0].semilogy(x,wkb,color=color,ls="--",label=f"{excess:g} eV exponential")
        ax[1].plot(x,exact/wkb,color=color,label=f"{excess:g} eV")
    for panel,label in zip(ax,["Transmission probability","Exact / exponential"]):
        panel.set(xlabel="Width (nm)",ylabel=label)
        panel.legend(frameon=False,fontsize=8)
        panel.spines[["right","top"]].set_visible(False)
    for ext in ("svg","pdf"):
        fig.savefig(figdir/f"barriers.{ext}")
    plt.close(fig)
    result=dict(model="constant mass, identical leads",mass_kg=MASS,h_Js=PLANCK,eV_J=EV,
                incident_ev=1.,examples=examples,width_nm=x.tolist(),sweep_by_excess_ev=sweep)
    (out/"model.json").write_text(json.dumps(result,indent=2,allow_nan=False))
    print(examples["single"],examples["double"])


if __name__=="__main__":
    run()
