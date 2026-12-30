"""Independent small-branch inversion and full-line quadrature for synthetic 08A."""
from decimal import Decimal as D, localcontext
import json
from math import exp, pi, sqrt
from pathlib import Path
from scipy.integrate import quad
from scipy.special import expit


def run():
    with localcontext() as ctx:
        ctx.prec=80
        e,h=D("1.602176634e-19"),D("6.62607015e-34")
        a,delta=D(".24"),D(".35")
        g0=2*e**2/h*10**9
        def signal(b):
            return g0*a*b/(delta**2+(a+b)**2/4)
        def invert(g):
            lo,hi=D(0),(4*delta**2+a**2).sqrt()
            assert 0<g<signal(hi)
            for _ in range(256):
                mid=(lo+hi)/2
                if signal(mid)<g:
                    lo=mid
                else:
                    hi=mid
            assert abs(signal(mid)-g)<D("1e-70")
            return mid
        g=dict(A=D("3.5"),B=D("8.5"),C=D("12"))
        widths={k:invert(v) for k,v in g.items()}
        kt=float(D("1.380649e-23")*300/e)
        lam=.60
        def integrand(E):
            return expit(-E/kt)*exp(-(lam-E)**2/(4*lam*kt))/sqrt(4*pi*lam*kt)
        value,error=quad(integrand,float("-inf"),float("inf"),epsabs=1e-16,epsrel=1e-13)
        rates={k:float(b)*value*2*pi/float(h/e) for k,b in widths.items()}
        pairs={}
        for k in "AB":
            scale=widths[k]/widths["C"]
            ratio=g[k]/g["C"]
            pairs[k]=dict(scale=str(scale),log_scale=str(scale.ln()),signal_ratio=str(ratio),
                          log_signal=str(ratio.ln()),crossing_nS=str(signal(widths[k])),
                          crossing_nS_at_scale_02=str(signal(widths[k]*5)))
        data=dict(G0_nS=str(g0),width_eV={k:str(b) for k,b in widths.items()},rates_s_inv=rates,
                  integral=value,quad_error=error,pairs=pairs,log_base="natural")
    path=Path("results/task_13D/oracle.json")
    path.parent.mkdir(exist_ok=True,parents=True)
    path.write_text(json.dumps(data,indent=2)+"\n")
    return data


if __name__=="__main__":
    print(run())
