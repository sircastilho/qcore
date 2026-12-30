import numpy as np
import pytest
from benchmarks.distance11i import clearance,oracle


@pytest.mark.parametrize("kind",["flat","cone","sphere","rounded"])
def test_clearance(kind):
    assert clearance(0,-.25,.15,kind)==pytest.approx(.1)
    d=np.array([.2,.6,1.,1.5])
    z=np.array([-.5,.1,.4,1.])
    np.testing.assert_allclose(clearance(d,z,.1,kind),oracle(d,z,.1,kind,.35,30.),atol=1e-12,rtol=0)


def test_disk_rim():
    assert clearance(.65,-.4,.1,"flat")==pytest.approx(.4)
    with pytest.raises(ValueError):
        clearance(-1,0,.1,"sphere")
