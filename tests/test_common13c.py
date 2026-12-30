import numpy as np
import pytest
from benchmarks.common13c import N,PITCH,SIGMA,exact,limit


def test_common_offset_preserves_slope_only():
    row=exact(1-10*PITCH*np.arange(N)+.0625)
    assert row["beta_per_nm"]==10 and row["beta_se"]==0
    assert row["apparent_intercept"]==1.0625 and row["intercept_se"]==SIGMA


def test_reject_inconsistent_even_if_endpoints_agree():
    y=1-10*PITCH*np.arange(N)
    y[8]+=1e-8
    with pytest.raises(ValueError,match="Inconsistent"):
        exact(y)


@pytest.mark.parametrize("rho",[0.,.8,.99,.9999])
def test_dense_gls_control(rho):
    i=np.arange(N)
    a=np.column_stack([np.ones(N),-PITCH*i])
    cov=SIGMA**2*rho**np.abs(i[:,None]-i)
    ref=np.linalg.inv(a.T@np.linalg.solve(cov,a))
    row=limit(rho)
    np.testing.assert_allclose([row["intercept_se"],row["beta_se"]],np.sqrt(np.diag(ref)),rtol=1e-10)


def test_last_float_before_singularity():
    rho=np.nextafter(1.,0.)
    row=limit(rho)
    assert row["beta_se"]>0
    assert row["beta_se"]/row["endpoint_beta_se"]==pytest.approx(1,rel=1e-12)
    assert limit(1.)["beta_se"]==0 and limit(1.)["intercept_se"]==SIGMA
