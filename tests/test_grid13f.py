"""Shared energy-grid controls for a masked synthetic scenario."""
import numpy as np
import pytest
from benchmarks.grid13f import LAM, MASK, compare, solve, HBAR
from benchmarks.oracle13f import factors, THERMAL_EV


def test_thermal_relation():
    for lam in (.0002,.02,.6,2.):
        red, ox = factors(lam,.1)
        assert abs(np.log(red/ox)+.1/THERMAL_EV) < 1e-12


def test_budget():
    with pytest.raises(ValueError,match="grid budget"):
        solve("small",LAM,np.ones_like(MASK))


@pytest.mark.parametrize("branch",["small","large"])
def test_shared(branch):
    pytest.importorskip("landauer_marcus")
    for row in compare(branch):
        for name in ("grid_error","oracle_error"):
            assert max(map(abs,row[name])) < 1e-11
    base, _, n = solve(branch,LAM,MASK)
    changed = LAM.copy()
    changed[1,1] = .6
    control, _, m = solve(branch,changed,MASK)
    assert n == m
    np.testing.assert_array_equal(base,control)
    changed[0,0] = .0002
    fine, w, p = solve(branch,changed,MASK)
    assert p > n
    np.testing.assert_allclose(fine[1:],base[1:],rtol=1e-11,atol=0)
    np.testing.assert_allclose(fine[0]*HBAR/w[0],factors(.0002,.1),rtol=1e-11,atol=0)
