import numpy as np
import pytest
from benchmarks.weights11i import fractions


@pytest.mark.parametrize("beta",[0,5,10,20])
def test_common_lift_cancels_even_when_raw_weights_underflow(beta):
    ids=np.array([0,1,1])
    d=np.array([0.,.125,.25])
    p,s=fractions(ids,d,beta)
    q,t=fractions(ids,d+200,beta)
    np.testing.assert_allclose(p,q,rtol=0,atol=1e-14)
    assert t==pytest.approx(s-beta*200)
    assert p.sum()==pytest.approx(1)


def test_decay_can_balance_unequal_areas():
    ids=np.array([0,1,1])
    p,_=fractions(ids,np.array([0.,.1,.1]),np.log(2)/.1)
    np.testing.assert_allclose(p,[.5,.5])


@pytest.mark.parametrize("beta",[-1,np.nan,np.inf])
def test_invalid_decay(beta):
    with pytest.raises(ValueError):
        fractions(np.array([0]),np.array([0.]),beta)
