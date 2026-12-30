import numpy as np
import pytest
from benchmarks.shaft11j import solid_clearance


@pytest.mark.parametrize("kind",["flat","sphere"])
def test_shaft(kind):
    assert solid_clearance(.5,1.,.1,kind)==pytest.approx(.05)
    assert solid_clearance(0,-.2,.1,kind)==pytest.approx(.1)
    assert solid_clearance(0,1.,.1,kind)==pytest.approx(-.1)
    rng=np.random.default_rng(119)
    d,z,a=rng.uniform(0,2,1000),rng.uniform(-1,1,1000),rng.uniform(0,.2,1000)
    values=solid_clearance(d,z,a,kind)
    assert np.all(solid_clearance(d,z-.1,a,kind)>=values)
    assert np.all(solid_clearance(d,z,a,kind,.45)<=values+1e-14)
    with pytest.raises(ValueError):
        solid_clearance(-1,1,.1,kind)


def test_corner():
    assert solid_clearance(.65,-.4,.1,"flat")==pytest.approx(.4)
    assert solid_clearance(.3,-.05,.1,"sphere")==pytest.approx(.05)
