from decimal import localcontext
import math
import numpy as np
import pytest
from benchmarks.attenuation13 import compare,K0
from benchmarks.oracle13 import solve


@pytest.mark.parametrize("widths,barriers",[
    (["0.2","0.3"],[1,4]),(["0.3","0.2"],[4,1]),(["0.25","0.25"],[1,4]),
    (["0","0"],[1,4]),(["0.25","0.25"],[1,1]),(["0.5","0"],[1,1]),
    (["0.2","0"],[1,4]),(["0","0.3"],[1,4])])
def test_boundary_solution(widths,barriers):
    with localcontext() as ctx:
        ctx.prec=70
        expected=solve(widths,barriers)
    result=compare(zip(map(float,widths),barriers))
    for k,f in [("T","exact_probability"),("wkb","wkb_probability")]:
        assert result[f]==pytest.approx(float(expected[k]),rel=2e-14,abs=0)


def test_closed_form_and_symmetries():
    rng=np.random.default_rng(130)
    for _ in range(100):
        d,u,e=rng.uniform(.01,2,3)
        p=compare([(d,u)],e)
        t=1/(1+(u+e)**2/(4*u*e)*math.sinh(K0*d*math.sqrt(u))**2)
        assert p["exact_probability"]==pytest.approx(t,rel=1e-13,abs=0)
        assert p["log_wkb_probability"]==2*p["log_wkb_amplitude"]
        half=compare([(d/2,u)]*2,e)
        assert half["log_exact_probability"]==pytest.approx(p["log_exact_probability"],abs=1e-13)
        stack=rng.uniform(.01,2,(5,2))
        assert compare(stack,e)["log_exact_probability"]==pytest.approx(compare(stack[::-1],e)["log_exact_probability"],abs=1e-12)


def test_log_preserved_at_underflow():
    x=compare([(200.,1.)])
    assert x["exact_probability"]==0
    assert math.isfinite(x["log_exact_probability"]) and x["log_exact_probability"] < -2000
    assert compare([])["exact_probability"]==1


@pytest.mark.parametrize("layer",[(-1,2),(1,0),(1,-1),(1,True),(1,float("nan")),(float("inf"),1)])
def test_invalid_layers(layer):
    with pytest.raises(ValueError):
        compare([layer])
