"""Common offset, independent log jitter and multiplicative axial scale errors."""
import json
import numpy as np
from benchmarks.coverage13c import X, SIGMA, BETA, OUT, estimator


def run():
    rng=np.random.default_rng(13031)
    n=30000
    common=rng.normal(0,SIGMA,(n,1))
    jitter=rng.standard_normal((n,len(X)))
    c=rng.choice([.95,1.05],n)
    inv=1/np.array([.95,1.05])
    w,_=estimator(0,True)
    rows=[]
    for sigma in (0.,.005,.025,.05):
        b=(1-BETA*X+common+sigma*jitter)@w
        var=sigma**2/np.sum((X-X.mean())**2)
        for scaled in (False,True):
            estimates=b/c if scaled else b
            target=var*np.mean(inv**2)+BETA**2*inv.var() if scaled else var
            np.testing.assert_allclose(estimates.var(),target,rtol=.04,atol=1e-24)
            rows.append(dict(sigma=sigma,scaled=scaled,sd=float(np.sqrt(target)),empirical=float(estimates.std())))
    OUT.mkdir(exist_ok=True,parents=True)
    (OUT/"mixed.json").write_text(json.dumps(dict(seed=13031,n=n,cases=rows),indent=2))
    return rows


if __name__=="__main__":
    print(run())
