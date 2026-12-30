"""Strict gain support and input controls."""
import math
import pytest
from benchmarks.gain13k import compare


@pytest.mark.parametrize("args",[
    (-1.,.2,(1.,1.)),(.1,math.inf,(1.,1.)),(.1,.2,(0.,1.)),
    (.1,.2,(1.,.5)),(.1,.2,(True,1.))])
def test_invalid_gain(args):
    with pytest.raises(ValueError):
        compare(*args,"small","large",True)


def test_peak_rounding():
    # Represented 0.1 exceeds 1/10, even though binary64 multiplication rounds to one.
    assert .1*10 == 1.
    assert compare(.1,.1,(10.,10.),"small","large",True) == set()
    assert compare(.125,.125,(8.,8.),"small","large",True) == {"="}
