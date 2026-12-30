"""Conditional width order under a shared positive rate multiplier."""
from itertools import product
import json
from math import isfinite
from pathlib import Path

LABELS = ("small","large")
CASES = dict(equal=((.5,.5),(.5,.5)), separated=((.2,.3),(.6,.7)), overlapping=((.3,.6),(.5,.8)),
             touching=((.3,.5),(.5,.7)), peak=((.95,1.1),(1.,1.)),
             zero=((0.,0.),(.1,.4)), ray=((0.,.2),(.5,.8)),
             unsupported=((1.1,1.2),(.1,.3)))


def support(band, label):
    lo,hi = band
    if label not in LABELS:
        raise ValueError("Unknown branch")
    if any(type(x) not in (int,float) or not isfinite(x) for x in band) or lo > hi:
        raise ValueError("Expected ordered finite normalized conductances")
    lo,hi = max(0.,lo), min(1.,hi)
    if lo > hi or (label == "large" and hi == 0):
        return None
    return lo,hi


def orders(a,b,left,right):
    """Possible signs for A versus B over the Cartesian product of supports."""
    x,y = support(a,left),support(b,right)
    if x is None or y is None:
        return set()
    signs = set()
    if left != right:
        if x[1] == y[1] == 1:
            signs.add("=")
        if min(x[0],y[0]) < 1:
            signs.add("<" if left == "small" else ">")
        return signs
    # On the large branch a zero lower bound is open for both supports.
    if max(x[0],y[0]) <= min(x[1],y[1]):
        signs.add("=")
    if x[0] < y[1]:
        signs.add("<" if left == "small" else ">")
    if x[1] > y[0]:
        signs.add(">" if left == "small" else "<")
    return signs


def summarize(a,b):
    pairs = {l+"_"+r:orders(a,b,l,r) for l,r in product(LABELS,repeat=2)}
    return dict(inputs=[a,b],pairs={k:sorted(v) for k,v in pairs.items()},
                shared=sorted(pairs["small_small"] | pairs["large_large"]),
                unrestricted=sorted(set().union(*pairs.values())))


if __name__ == "__main__":
    rows = {name:summarize(*bands) for name,bands in CASES.items()}
    Path("results/task_13J/orders.json").write_text(json.dumps(rows,indent=2))
    for k,v in rows.items():
        print(k,v["pairs"])
