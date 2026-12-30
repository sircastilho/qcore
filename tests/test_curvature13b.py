import pytest
import numpy as np
from benchmarks.curvature13b import window


@pytest.mark.parametrize("excess",[1.,4.])
def test_single_barrier_fit_windows(excess):
    rows=[window(a,excess) for a in (0.,.1,.3,.5,.9)]
    for r in rows:
        assert r["bare_fit"]["beta_per_nm"]==pytest.approx(r["bare_beta_per_nm"])
        assert r["bare_fit"]["peak"]<1e-12
        assert r["exact_fit"]["beta_per_nm"]==pytest.approx(r["analytic_beta_per_nm"])
        assert abs(sum(r["exact_fit"]["residual"]))<1e-12
    assert rows[0]["local_beta_per_nm"][0]==0.
    assert rows[0]["exact_fit"]["rms"]>rows[-1]["exact_fit"]["rms"]
    assert rows[-1]["exact_fit"]["beta_per_nm"]==pytest.approx(rows[-1]["bare_beta_per_nm"],rel=.0002)


def test_shape_depends_on_excess():
    # At E = V-E, log T = -2 log cosh(kappa*d).
    equal=window(0.,1.)
    x=np.array(equal["width_nm"])
    np.testing.assert_allclose(equal["exact_logT"],-2*np.log(np.cosh(x*equal["bare_beta_per_nm"]/2)),atol=1e-14)
    # Overshoot requires factor > 2. Excess 4 gives 25/16; excess 9 gives 25/9.
    medium=window(.1,4.)
    assert medium["exact_fit"]["beta_per_nm"]<medium["bare_beta_per_nm"]
    high=window(.1,9.)
    assert high["exact_fit"]["beta_per_nm"]>high["bare_beta_per_nm"]
