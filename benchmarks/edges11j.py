"""Ungated single-atom lens weights for the nine 11I rim misses, in nm."""
import json
from math import asin, exp, sqrt
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from benchmarks.weights11i import molecule, BETAS, PRIOR, OUT
from benchmarks.rim11i import R, lens


def integral(d, a, beta):
    """Use a radial coordinate about the atom center and the visible angular span."""
    if not (max(R,a)<d<R+a and a>0 and 0<=beta<np.inf):
        raise ValueError("Expected a positive external lens and nonnegative decay")
    lower=d-R
    top=sqrt((a-lower)*(a+lower))
    def f(r):
        angle=4*asin(sqrt((R-d+r)*(R+d-r)/(4*d*r)))
        gap=top-sqrt((a-r)*(a+r))
        return r*angle*exp(-beta*gap)
    value,error=quad(f,lower,a,epsabs=1e-18,epsrel=1e-10)
    assert error<=max(1e-18,value*1e-10)
    return value


def cartesian(d,a,beta,n=48):
    """Separate Gaussian check along and perpendicular to the center line."""
    q,w=np.polynomial.legendre.leggauss(n)
    mid=(d*d+a*a-R*R)/(2*d)
    lower=d-R
    top=np.sqrt(a*a-lower*lower)
    value=0.
    for l,r in [(lower,mid),(mid,a)]:
        theta=(q+1)*np.pi/4
        x=l+(r-l)*np.sin(theta)**2
        dx=(r-l)*np.sin(2*theta)*np.pi/4
        y=np.sqrt(np.minimum(a*a-x*x,R*R-(d-x)**2))
        z=np.sqrt(a*a-x[:,None]**2-(y[:,None]*np.sin(theta))**2)
        value+=np.sum(w*dx*y*(np.exp(-beta*(top-z))@(w*np.cos(theta)*np.pi/2)))
    return float(value)


def run():
    xyz,a,owner,info=molecule()
    h=np.load(PRIOR/"probe.npz")["h0"]
    miss=np.isnan(np.load(OUT/"maps.npz")["eff"][0,2,0])
    rows=[]
    for j,i in np.argwhere((h>0)&miss):
        center=[(int(i)-40)/10,(int(j)-40)/10]
        d=np.linalg.norm(xyz[:,:2]-center,axis=1)
        k,=np.flatnonzero(d<R+a)
        label=info["labels"][owner[k]]
        ref=lens(d[k],a[k])
        values=[integral(d[k],a[k],b) for b in BETAS]
        check=[cartesian(d[k],a[k],b) for b in BETAS]
        np.testing.assert_allclose(values[0],ref,rtol=1e-10,atol=0)
        np.testing.assert_allclose(values,check,rtol=1e-8,atol=0)
        assert all(u>v>0 for u,v in zip(values,values[1:]))
        rows.append(dict(rc=[int(j),int(i)],center_nm=center,source_row=info["protein_rows"][k],
                         label=label,analytic_area_nm2=ref,weighted_nm2=values,cartesian_nm2=check,
                         fractions=[{label:1.} for b in BETAS],effective=[1.]*len(BETAS)))
    assert len(rows)==9
    path=Path("results/task_11J/edges.json")
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(dict(sha256=info["sha256"],radius_nm=R,beta_per_nm=BETAS,rows=rows),
                               indent=2,allow_nan=False))
    return rows


if __name__=="__main__":
    print(len(run()))
