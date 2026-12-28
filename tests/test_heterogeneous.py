import pytest
import numpy as np
from benchmarks.heterogeneous import medians, scenario, CASES
from tests.test_stm_map import scenario as sample


@pytest.mark.parametrize("key",["tip_ev","transfer_scale"])
@pytest.mark.parametrize("bad",[True,[.1,.2],np.zeros((2,2)),np.full((2,2),np.inf)])
def test_invalid_field(tmp_path,key,bad):
    with pytest.raises(ValueError):
        sample(tmp_path,**{key:bad})


@pytest.mark.parametrize("changes",list(CASES.values()))
def test_pixel_controls(changes):
    pytest.importorskip("landauer_marcus")
    r = scenario(**changes)
    base = scenario()
    np.testing.assert_allclose(r.reduction_per_s[:,:2],base.reduction_per_s[:,:2])
    np.testing.assert_allclose(r.reduction_per_s,r.oxidation_per_s)
    a = changes.get("tip_ev",.24)
    b = r.inferred_width_eV[:,2]
    np.testing.assert_allclose(a*b/(.35**2+(a+b)**2/4)*7.74809172986e-5,r.conductance_S[:,2])
    if "transfer_scale" in changes:
        without = scenario(**{k:v for k,v in changes.items() if k!="transfer_scale"})
        np.testing.assert_allclose(r.reduction_per_s[:,2],.2*without.reduction_per_s[:,2])


def test_independent_crossover():
    pytest.importorskip("landauer_marcus")
    x = .7193948298064611
    for param,value in [("lambda_ev",x),("transfer_scale",.2916506639385629)]:
        a,_,c = medians(**{param:value})
        assert a == pytest.approx(c,rel=1e-9)
    assert medians(lambda_ev=x-.001)[2] > a > medians(lambda_ev=x+.001)[2]
