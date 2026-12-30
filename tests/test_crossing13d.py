import numpy as np
import pytest
from benchmarks.crossing13d import evaluate
from benchmarks.oracle13d import run


@pytest.mark.parametrize("arm,x",[("combined",1),("signal",-1),("scale",np.nan),("scale",True)])
def test_invalid_axes(arm,x):
    with pytest.raises(ValueError):
        evaluate(arm,x)


def test_independent_crossings(tmp_path,monkeypatch):
    pytest.importorskip("landauer_marcus.spatial")
    monkeypatch.chdir(tmp_path)
    oracle=run()
    source=evaluate("signal",0.)
    for j,k in enumerate("ABC"):
        assert source["median"][j]==pytest.approx(oracle["rates_s_inv"][k],rel=1e-11)
        assert source["widths_eV"][1][j]==pytest.approx(float(oracle["width_eV"][k]),rel=1e-11,abs=0)
    for j,k in enumerate("AB"):
        for arm in ("signal","scale"):
            x=-float(oracle["pairs"][k]["log_"+arm])
            m=evaluate(arm,x)["median"]
            assert m[2]==pytest.approx(m[j],rel=1e-12)
            assert evaluate(arm,x-.000001)["median"][2]>m[j]
            assert evaluate(arm,x+.000001)["median"][2]<m[j]
