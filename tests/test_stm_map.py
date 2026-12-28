import numpy as np
import pytest
from benchmarks.stm_example import META, OPTIONS
from qcore_maps import load_map
from qcore_stm import rate_map


def scenario(tmp_path, observable="linear_conductance", selection=None, **kw):
    path = tmp_path/"map.csv"
    path.write_text("12,18\n-1,nan\n")
    source = load_map(path, dict(META, observable=observable))
    if selection is None:
        selection = [[True,False],[True,True]]
    return rate_map(source, selection=selection, **(dict(OPTIONS, branch="small") | kw))


@pytest.mark.parametrize("kw", [dict(observable="height"),dict(observable="dI/dV"),
    dict(selection=[[1,0],[0,1]]),dict(lambda_ev=[.6,.5]),dict(lambda_ev=0),dict(temperature_k=1e-9)])
def test_reject(tmp_path, kw):
    with pytest.raises(ValueError):
        scenario(tmp_path, **kw)


@pytest.mark.parametrize("branch", ["small","large"])
def test_inverse_and_absolute_rate(tmp_path, branch):
    pytest.importorskip("landauer_marcus")
    r = scenario(tmp_path, branch=branch, lambda_ev=np.full((2,2),.6))
    assert r.active.tolist() == [[True,False],[True,False]]
    assert r.admissible.tolist() == [[True,False],[False,False]]
    w = r.inferred_width_eV[0,0]
    assert (w < .24) == (branch == "small")
    assert .24*w/(.35**2+(.24+w)**2/4)*7.74809172986e-5 == pytest.approx(12e-9,rel=1e-9,abs=0)
    assert np.isnan(r.reduction_per_s[~r.admissible]).all()
    assert r.reduction_per_s[0,0] == pytest.approx(r.oxidation_per_s[0,0])
    if branch=="small":
        assert r.reduction_per_s[0,0] == pytest.approx(68177476.45536,rel=1e-9)
