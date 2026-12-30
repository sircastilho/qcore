"""Attainable width orders under shared or independent positive gain."""
from fractions import Fraction
from itertools import product
import json
from math import isfinite
from pathlib import Path

LABELS = ("small","large")
CASES = dict(overlap=(.5,.625,(.75,1.25)),equal=(.5,.5,(.75,1.25)),
             peak=(.5,.75,(1.,2.)),zero=(0.,.5,(1.,2.)),
             excluded=(.5,1.25,(1.,2.)),point=(.25,.5,(1.,1.)))


def compare(a,b,gain,left,right,shared):
    """Order A relative to B on feasible pairs, using exact represented inputs."""
    lo,hi = gain
    if type(shared) is not bool or left not in LABELS or right not in LABELS:
        raise ValueError("Require Boolean gain policy and two branch labels")
    if any(type(v) not in (float,int) or not isfinite(v) for v in (a,b,lo,hi)):
        raise ValueError("Require finite numeric inputs")
    if min(a,b)<0 or not 0<lo<=hi:
        raise ValueError("Require nonnegative signals and ordered positive gains")
    a,b,lo,hi = map(Fraction,(a,b,lo,hi))
    if (a==0 and left=="large") or (b==0 and right=="large") or max(a,b)*lo>1:
        return set()
    if shared and left==right:
        if a==b:
            return {"="}
        return {"<" if (a<b)==(left=="small") else ">"}
    if shared and max(a,b)>0:
        hi = min(hi,1/max(a,b))
    x,y = [(s*lo,min(1,s*hi)) for s in (a,b)]
    if left!=right:
        result = {"="} if x[1]==y[1]==1 else set()
        if min(x[0],y[0])<1:
            result.add("<" if left=="small" else ">")
        return result
    signs = set()
    if x[0]<=y[1] and y[0]<=x[1]:
        signs.add("=")
    if x[0]<y[1]:
        signs.add("<" if left=="small" else ">")
    if y[0]<x[1]:
        signs.add(">" if left=="small" else "<")
    return signs


if __name__ == "__main__":
    rows = []
    for name,(a,b,gain) in CASES.items():
        for left,right in product(LABELS,repeat=2):
            common = compare(a,b,gain,left,right,True)
            independent = compare(a,b,gain,left,right,False)
            assert common <= independent
            rows.append(dict(case=name,a=a,b=b,gain=gain,left=left,right=right,
                             shared=sorted(common),independent=sorted(independent)))
    Path("results/task_13K/gain.json").write_text(json.dumps(rows,indent=2))
    print(sum(r["shared"]!=r["independent"] for r in rows))
