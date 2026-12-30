"""Synthetic closed input intervals relative to the exact model peak."""
from decimal import Decimal as D, localcontext
from math import isfinite
import json
from pathlib import Path

CASES = [(-.2,-.1),(-.1,0.),(0.,0.),(-.1,.25),(.4,.6),(.9999,1.01),
         (1.,1.),(1.01,1.1),(0.,1.),(.999999,1.),(.99999999,1.)]


def _pair(x):
    if x == 0:
        return 0., None
    with localcontext() as ctx:
        ctx.prec = 100
        u = D.from_float(x)
        peak = D(".74")
        # m - peak = (a + peak) (1 - u) / u
        excess = D(".98")*(1-u)/u
        high = peak + excess + (excess*(2*peak+excess)).sqrt()
        low = peak**2/high
        if not isfinite(float(high)) or float(low) == 0:
            raise OverflowError("Finite roots outside binary64 output range")
        return float(low), float(high)


def branches(lo, hi):
    """Closed bounds in peak units. Null upper endpoint denotes an unbounded ray."""
    if any(type(v) not in (int,float) or not isfinite(v) for v in (lo,hi)) or lo > hi:
        raise ValueError("Require ordered finite normalized endpoints")
    left, right = max(0.,lo), min(1.,hi)
    result = dict(small=None,large=None,below=lo<0,above=hi>1)
    if left <= right:
        small_lo, large_hi = _pair(left)
        small_hi, large_lo = _pair(right)
        result["small"] = (small_lo, small_hi)
        if right > 0:
            result["large"] = (large_lo, large_hi)
    return result


if __name__ == "__main__":
    rows = [dict(input=[lo,hi],**branches(lo,hi)) for lo,hi in CASES]
    Path("results/task_13I/intervals.json").write_text(json.dumps(rows,indent=2,allow_nan=False))
    for r in rows:
        print(r["input"],r["small"],r["large"])
