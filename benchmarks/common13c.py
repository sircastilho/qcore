"""Rank-one Gaussian noise and AR(1) limit for synthetic calibrated positions."""
from pathlib import Path
from math import fsum, isfinite, nextafter, sqrt
import json
import numpy as np

N=17
PITCH=.025
SIGMA=.05


def exact(y):
    """All random deviations coincide. Every adjacent contrast is deterministic."""
    y=np.asarray(y)
    if y.shape!=(N,) or y.dtype.kind not in "iuf" or not np.isfinite(y).all():
        raise ValueError("Require 17 finite log observations")
    y=y.astype(float)
    difference=float(y[-1])-float(y[0])
    beta=-difference/((N-1)*PITCH)
    if not isfinite(beta):
        raise ValueError("Unrepresentable slope")
    prediction=y[0]+difference*(np.arange(N)/(N-1))
    tolerance=32*np.finfo(float).eps*max(1.,float(np.max(np.abs(y))))
    if np.max(np.abs(prediction-y))>tolerance:
        raise ValueError("Inconsistent with a straight line plus a single common offset")
    return dict(beta_per_nm=beta,apparent_intercept=float(y[0]),beta_se=0.,
                intercept_se=SIGMA,tolerance=float(tolerance))


def limit(rho):
    """AR(1) innovation precision on centered columns. No covariance inversion."""
    if not isfinite(rho) or not 0<=rho<=1:
        raise ValueError("Require correlation in [0, 1]")
    delta=1-rho
    t=delta*(1+rho)
    center=(N-1)*PITCH/2
    x=[i*PITCH-center for i in range(N)]
    energy=t*center**2+fsum((PITCH+delta*v)**2 for v in x[:-1])
    v=SIGMA**2*t/energy
    mean_v=SIGMA**2*(1+rho)/(2+(N-2)*delta)
    return dict(rho=rho,beta_se=sqrt(v),intercept_se=sqrt(mean_v+center**2*v),
                endpoint_beta_se=SIGMA*sqrt(2*delta*fsum(rho**j for j in range(N-1)))/(2*center))


def run():
    y=1-10*PITCH*np.arange(N)+.0625
    cases=[limit(r) for r in [0,.8,.99,.9999,1-1e-8,1-1e-12,nextafter(1.,0.),1.]]
    out=Path("results/task_13C/common.json")
    out.parent.mkdir(parents=True,exist_ok=True)
    out.write_text(json.dumps(dict(scope="Synthetic calibrated AR(1), known sigma and correlation",
        n=N,pitch_nm=PITCH,sigma_log=SIGMA,intercept=1.,beta_per_nm=10.,common_offset=.0625,
        exact=exact(y),cases=cases),allow_nan=False,indent=2))
    for case in cases:
        print(case)


if __name__=="__main__":
    run()
