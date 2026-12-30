"""Two synthetic patches with fixed projected support and variable lift."""
import json
from fractions import Fraction
from math import exp, fsum, isfinite, log
from pathlib import Path


def shares(area, gap, beta, lift):
    """Lengths in nm, areas in nm² and coefficients in inverse nm."""
    if not len(area) or not isfinite(lift) or lift < 0:
        raise ValueError("Expected nonempty support and finite nonnegative lift")
    patches = []
    for a, d, b in zip(area, gap, beta, strict=True):
        if not (0 < a and d >= 0 and b >= 0 and all(map(isfinite, (a,d,b)))):
            raise ValueError("Invalid area, gap or decay")
        # Preserve small differences before introducing a large common offset.
        # Exact binary-input products are inexpensive for this patch control.
        loss = Fraction(float(b))*(Fraction(float(d))+Fraction(float(lift)))
        patches.append((log(a),loss))
    offset = min(loss for _,loss in patches)
    try:
        logs = [la-float(loss-offset) for la,loss in patches]
        absolute_offset = float(offset)
    except OverflowError as error:
        raise ValueError("Unrepresentable log weight") from error
    m = max(logs)
    scaled = [exp(w-m) for w in logs]
    total = fsum(scaled)
    return dict(lift_nm=lift, fractions=[x/total for x in scaled],
                log_total_nm2=(m+log(total))-absolute_offset, effective=total**2/fsum(x*x for x in scaled))


def run():
    area, gap = [.02,.01], [0.,0.]
    crossing = log(2)/15
    rows = []
    for beta in ([10,10],[20,5],[5,20]):
        samples = [shares(area,gap,beta,l) for l in (0,crossing,.05,.1,.2)]
        rows.append(dict(beta_per_nm=beta,samples=samples))
    out = Path("results/task_11J/heterogeneous.json")
    out.parent.mkdir(exist_ok=True,parents=True)
    out.write_text(json.dumps(dict(scope="Synthetic patches only. No calibrated assignments.",
        area_nm2=area,gap_nm=gap,cases=rows),allow_nan=False,indent=2)+"\n")


if __name__=="__main__":
    run()
