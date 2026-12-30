"""Independent numerical review of the article's structural and physical controls."""
import json
from pathlib import Path
from math import exp, pi, sqrt
import numpy as np
from scipy.special import roots_legendre, expit
from scipy.stats import norm

E = 1.602176634e-19
H = 6.62607015e-34
K = 1.380649e-23


def structural():
    # Include the duplicated area controls to test invariance under replication.
    samples = []
    for shape in ("cone","rounded","sphere","flat"):
        with np.load(f"results/task_12G/{shape}.npz") as record:
            samples.extend(record["mass"])
    p = np.stack(samples)
    interior = np.concatenate([p[:,1:-1,1:-1],p[:,2:,1:-1],p[:,:-2,1:-1],
                               p[:,1:-1,2:],p[:,1:-1,:-2]])
    mask = np.isfinite(interior).all(axis=(0,3))
    assert mask.sum() == 3638
    a = interior[:,mask]
    np.testing.assert_allclose(a.sum(-1),1,atol=1e-12,rtol=0)
    assert a.min() >= 0
    means = []
    for block in (a[2:16:4],a[:16],a):
        shared = np.minimum.reduce(block).sum(-1)
        overlap = np.ones_like(shared)
        for i,row in enumerate(block[:-1]):
            pair = np.minimum(block[i+1:],row).sum(-1)
            overlap = np.minimum(overlap,pair.min(0))
        assert np.all(shared <= overlap+1e-12)
        means.append([shared.mean(),1-overlap.mean()])
    np.testing.assert_allclose(means,[[.91880,.08118],[.74971,.24945],[.58424,.41515]],
                               atol=5e-6,rtol=0)
    return means


def barrier():
    scale = sqrt(2*9.1093837139e-31*E)*2*pi/H
    z = exp(-scale*.5e-9)
    # At equal wave numbers match psi and derivative for reflected,
    # left-decaying, right-decaying and outgoing amplitudes.
    r, _, _, t = np.linalg.solve([[1,-1,-z,0],[-1j,1,-z,0],
                                   [0,z,1,-1],[0,-z,1,-1j]],[-1,-1j,0,0])
    assert abs(abs(r)**2 + abs(t)**2-1)<1e-14
    np.testing.assert_allclose([abs(t)**2,z*z],[.02355,.00596],rtol=0,atol=5e-6)
    return dict(matched=abs(t)**2,exponential=z*z)


def rates():
    samples = json.loads(Path("docs/article/evidence/balance.json").read_text())
    assert len(samples)==42
    # Independent quadrature of standardized normal expectations, +/- 14 sigma.
    nodes, weights = roots_legendre(48)
    bounds = np.linspace(-14,14,113)
    x = (bounds[:-1,None]+.125+.125*nodes).ravel()
    w = np.tile(.125*weights,112)*norm.pdf(x)
    errors = []
    for row in samples:
        u = K*row["T_K"]/E
        d = row["d_eV"]
        s = sqrt(1.2*u)
        red = w @ expit(-(d+.6+s*x)/u)
        ox = w @ expit((d-.6+s*x)/u)
        b = row["width_eV"]
        ratio = np.array(row["rates_per_s"])*H/(2*pi*E*b)/[red,ox]
        g = 2*E**2/H*.24*b/(.35**2+(.24+b)**2/4)
        errors.append([max(abs(ratio-1)),abs(np.log(red/ox)+d/u),abs(g/12e-9-1)])
    maxima = np.max(errors,axis=0)
    assert max(maxima)<1e-12
    u = K*300/E
    discrete = 2*pi/(H/(2*pi*E))*.001**2*norm.pdf(.1,loc=-.6,scale=sqrt(1.2*u))
    return dict(max_normalized_relative_error=maxima[0],max_log_balance_error=maxima[1],
                max_forward_relative_error=maxima[2],marcus_example_per_s=discrete)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Checks require enabled assertions")
    out = Path("results/task_19")
    out.mkdir(exist_ok=True,parents=True)
    data = dict(structural=structural(),barrier=barrier(),rates=rates())
    (out/"math.json").write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")
    print(data)
