"""Synthetic fit-window sensitivity for one barrier with matched leads."""
import json
from pathlib import Path
import numpy as np
from benchmarks.attenuation13 import compare, K0


def linear(x, y):
    intercept, slope = np.polynomial.polynomial.polyfit(x, y, 1)
    residual = y-(intercept+slope*x)
    return dict(intercept=float(intercept), beta_per_nm=float(-slope),
                residual=residual.tolist(), rms=float(np.sqrt(np.mean(residual**2))),
                peak=float(np.max(np.abs(residual))))


def window(start, excess):
    """Fixed incident energy 1 eV, width pitch 0.005 nm, span 0.100 nm."""
    x = start + np.arange(21)*.005
    rows = [compare([(float(d), excess)]) for d in x]
    exact = np.array([r["log_exact_probability"] for r in rows])
    bare = np.array([r["log_wkb_probability"] for r in rows])
    kappa = K0*np.sqrt(excess)
    factor = (1+excess)**2/(4*excess)
    s = np.sinh(kappa*x)
    closed = -np.log1p(factor*s*s)
    derivative = kappa*factor*np.sinh(2*kappa*x)/(1+factor*s*s)
    dx = x-x.mean()
    beta = -float(dx@(closed-closed.mean())/(dx@dx))
    fit = linear(x,exact)
    np.testing.assert_allclose(exact,closed,atol=1e-13,rtol=0)
    np.testing.assert_allclose(fit["beta_per_nm"],beta,atol=1e-12,rtol=0)
    return dict(excess_eV=excess,width_nm=x.tolist(),exact_logT=exact.tolist(),
                bare_logT=bare.tolist(),exact_fit=fit,bare_fit=linear(x,bare),
                analytic_beta_per_nm=beta,local_beta_per_nm=derivative.tolist(),
                bare_beta_per_nm=float(2*kappa))


def run():
    out=Path("results/task_13B/curvature.json")
    out.parent.mkdir(exist_ok=True,parents=True)
    cases=[window(a,q) for q in (1.,4.) for a in (0.,.1,.3,.5,.9)]
    out.write_text(json.dumps(dict(incident_eV=1.,scope="Synthetic matched leads",
                                   cases=cases,preliminary_failure="Two passed and one failed: expected overshoot for 4 eV excess at 0.1 to 0.2 nm. Factor 25/16 is below 2. Retained negative control and added 9 eV stress case.",stress=window(.1,9.)),indent=2,allow_nan=False))
    for r in cases:
        print(r["excess_eV"],r["width_nm"][0],r["exact_fit"]["beta_per_nm"],
              r["exact_fit"]["rms"],r["bare_beta_per_nm"])


if __name__=="__main__":
    run()
