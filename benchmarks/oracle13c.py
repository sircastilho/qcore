"""Exact AR(1) GLS reference for attenuation, the negative of the fitted slope."""
from fractions import Fraction as F
from pathlib import Path
import json


def run():
    n=17
    sigma=F(1,20)
    x=[F(i,40) for i in range(n)]
    rows=[]
    for assumed in (F(0),F(4,5)):
        def precision(v):
            padded=[F(0),*v,F(0)]
            return [((1+(assumed**2 if 0<i<n-1 else 0))*z-assumed*(padded[i]+padded[i+2]))
                    /((1-assumed**2)*sigma**2) for i,z in enumerate(v)]
        ones=precision([1]*n)
        for free in (True,False):
            shift=sum(precision(x))/sum(ones) if free else F(0)
            u=precision([z-shift for z in x])
            estimated=1/sum(z*v for z,v in zip(x,u))
            w=[-v*estimated for v in u]
            assert sum(z*v for z,v in zip(x,w))==-1
            if free:
                assert sum(w)==0
            for rho in (F(0),F(4,5),F(1)):
                actual=sigma**2*sum(a*b*rho**abs(i-j) for i,a in enumerate(w) for j,b in enumerate(w))
                assert actual>=0
                if assumed==rho:
                    assert estimated==actual
                if rho==1:
                    assert actual==(sigma*sum(w))**2
                rows.append(dict(assumed=float(assumed),rho=float(rho),free=free,
                                 weights=list(map(float,w)),estimated=float(estimated),actual=float(actual),
                                 exact=dict(weights=list(map(str,w)),estimated=str(estimated),actual=str(actual))))
    data=dict(n=n,pitch_nm=.025,sigma_log=float(sigma),variance_unit="nm^-2",rows=rows)
    out=Path("results/task_13C/oracle.json")
    out.parent.mkdir(parents=True,exist_ok=True)
    out.write_text(json.dumps(data,indent=2)+"\n")
    return data


if __name__=="__main__":
    for r in run()["rows"]:
        print(r["assumed"],r["free"],r["rho"],r["estimated"],r["actual"])
