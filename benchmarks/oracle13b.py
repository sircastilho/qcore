"""Exact slope variance for equally spaced OLS with fitted intercept."""
from fractions import Fraction as F
from pathlib import Path
import json
from math import sqrt


def run():
    pitch,sigma=F(1,40),F(1,20)
    rows=[]
    for last in (8,16,32):
        n=last+1
        centered=[pitch*(i-F(last,2)) for i in range(n)]
        ss=sum(z*z for z in centered)
        weights=[z/ss for z in centered]
        assert sum(weights)==0 and sum(w*i*pitch for i,w in enumerate(weights))==1
        for rho in (F(0),F(4,5),F(1)):
            variance=sigma**2*sum(a*b*rho**abs(i-j) for i,a in enumerate(weights)
                                  for j,b in enumerate(weights))
            assert variance>=0
            if rho==0:
                assert variance==12*sigma**2/(pitch**2*n*(n*n-1))
            if rho==1:
                assert variance==0
            rows.append(dict(last=last,n=n,rho=float(rho),span_nm=float(last*pitch),
                             exact=str(variance),variance_nm2_inv=float(variance),
                             sd_nm_inv=sqrt(variance)))
    data=dict(pitch_nm=float(pitch),sigma_log=float(sigma),intercept=True,rows=rows)
    path=Path("results/task_13B/oracle.json")
    path.parent.mkdir(exist_ok=True,parents=True)
    path.write_text(json.dumps(data,indent=2)+"\n")
    return data


if __name__=="__main__":
    for row in run()["rows"]:
        print(row["n"],row["rho"],row["sd_nm_inv"])
