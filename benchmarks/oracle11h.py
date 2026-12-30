"""Independent direct tip-height optimization, distances in nm."""
from decimal import Decimal as D, localcontext
import json
import math
from pathlib import Path

import numpy as np


def reference(rho, atom, kind, radius, angle):
    """Scalar ternary search on the concave feasible section, no analytic offsets."""
    with localcontext() as ctx:
        ctx.prec=90
        x,a,r=map(D.from_float,(rho,atom,radius))
        left=max(D(0),x-a)
        right=x+a
        if kind in ("flat","sphere"):
            right=min(right,r)
        if left>right:
            return -math.inf
        slope=D.from_float(1/math.tan(math.radians(angle)))
        c=(1+slope*slope).sqrt()
        join=r*slope/c
        def height(u):
            top=((a-abs(x-u))*(a+abs(x-u))).sqrt()
            if kind=="flat":
                return top
            if kind=="cone":
                return top-u*slope
            if kind=="rounded" and u>join:
                return top-(slope*u+r*(1-c))
            return top-r+(r*r-u*u).sqrt()
        best=max(height(left),height(right))
        for _ in range(140):
            step=(right-left)/3
            p,q=left+step,right-step
            hp,hq=height(p),height(q)
            best=max(best,hp,hq)
            if hp<hq:
                left=p
            else:
                right=q
        return float(best)


def run():
    from benchmarks.tip11h import contact
    rng=np.random.default_rng(118)
    records=[]
    for kind in ("flat","sphere","cone","rounded"):
        cases=[(float(rho),float(a),float(r),float(angle)) for rho,a,r,angle in
               rng.uniform([0,.08,.12,8],[2,.25,2.,82],(180,4))]
        for a,r in ((.125,.375),(.17,.35),(.15,.8)):
            for angle in (15.,30.,60.):
                join=(a+r)*math.cos(math.radians(angle))
                cases.extend((x,a,r,angle) for x in (0.,a,r,join,
                    math.nextafter(join,0.),math.nextafter(join,math.inf),
                    math.nextafter(a+r,0.),a+r,math.nextafter(a+r,math.inf)))
        for x,a,r,theta in cases:
            ref=reference(x,a,kind,r,theta)
            actual=float(contact(np.array([x]),np.array([a]),kind,radius=r,angle=theta)[0])
            valid=math.isclose(ref,actual,rel_tol=0,abs_tol=1e-11)
            records.append(dict(kind=kind,rho=x,atom=a,radius=r,angle=theta,
                                exact_ref=ref if math.isfinite(ref) else None,
                                observed=actual if math.isfinite(actual) else None,
                                absolute_error=abs(ref-actual) if math.isfinite(ref) and math.isfinite(actual) else None,
                                passed=valid))
    data=dict(seed=118,tolerance_nm=1e-11,null="no finite contact",tested=len(records),
              failed=sum(not r["passed"] for r in records),records=records)
    out=Path("results/task_11H/oracle.json")
    out.parent.mkdir(parents=True,exist_ok=True)
    if out.exists() and out.read_text()!=json.dumps(data,indent=2):
        out.with_name("oracle-"+str(len(list(out.parent.glob("oracle-*.json"))))+".json").write_bytes(out.read_bytes())
    out.write_text(json.dumps(data,indent=2,allow_nan=False))
    print(data["tested"],data["failed"],max(r["absolute_error"] or 0 for r in records))
    for r in [r for r in records if not r["passed"]][:3]:
        print(r)
    assert not data["failed"]


if __name__=="__main__":
    run()
