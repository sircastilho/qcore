"""Branch endpoint limits and support diagnostics."""
import math
import pytest
from benchmarks.interval13i import branches


@pytest.mark.parametrize("lo,hi",[(1.,0.),(False,1.),(math.nan,1.),(0.,math.inf)])
def test_invalid(lo,hi):
    with pytest.raises(ValueError):
        branches(lo,hi)


def test_zero_and_infinity():
    assert branches(0.,0.)["large"] is None
    assert branches(-.1,1.2) == dict(small=(0.,.74),large=(.74,None),below=True,above=True)
    with pytest.raises(OverflowError):
        branches(math.ulp(0.),.1)


def test_peak_limit():
    for u in (.99999999,math.nextafter(1.,0.)):
        pair = branches(u,1.)
        lo,hi = pair["small"][0],pair["large"][1]
        assert lo < .74 < hi
        assert (hi-lo)/math.sqrt(1-u) == pytest.approx(2*math.sqrt(2*.74*.98),rel=1e-7)
