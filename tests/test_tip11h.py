import numpy as np
import pytest
from benchmarks.tip11h import contact


@pytest.mark.parametrize("shape", ["flat","sphere","cone","rounded"])
def test_axis_and_point(shape):
    radii = np.array([0.,.15,.21])
    result = contact([[0.],[.1]],radii,shape)
    np.testing.assert_allclose(result[0], radii)
    assert np.all(result[1] <= radii)
    assert np.isfinite(result).all()


@pytest.mark.parametrize("shape,rim", [("flat",0.),("sphere",-.5)])
def test_closed_rim(shape,rim):
    d = np.array([np.nextafter(.75,0),.75,np.nextafter(.75,1)])
    z = contact(d,.25,shape,radius=.5)
    assert z[0] > z[1] == rim and z[2] == -np.inf


@pytest.mark.parametrize("shape,r", [("cone",0.),("rounded",.4)])
def test_tangent(shape,r):
    a=.2
    join=(r+a)*np.cos(np.pi/6)
    h=1e-7
    values=contact(join+np.array([-h,0,h]),a,shape,radius=.4)
    assert values[1]==pytest.approx((a+r)/2-r)
    np.testing.assert_allclose(np.diff(values)/h,-np.sqrt(3),atol=3e-6)


@pytest.mark.parametrize("args", [(-1,0,"flat"),(0,-1,"rounded"),(0,1,"wrong"),
    (np.nan,0,"flat"),(1,np.inf,"sphere"),(0,0,"sphere",0),(0,0,"cone",1,90),
    (0,1,"cone",1,0),(True,0,"cone"),(0,0,"flat",np.inf)])
def test_invalid(args):
    with pytest.raises(ValueError):
        contact(*args)


@pytest.mark.parametrize("shape",["flat","sphere"])
def test_rounded_sum_is_outside_exact_support(shape):
    # The represented sum rounds upward to .52.
    assert contact(.52,.17,shape,radius=.35)==-np.inf


@pytest.mark.parametrize("shape",["flat","sphere"])
def test_rounded_sum_inside_exact_support(shape):
    # The represented sum rounds down to .5.
    floor = -.4 if shape=="sphere" else 0.
    assert contact(.5,.1,shape,radius=.4)>floor
