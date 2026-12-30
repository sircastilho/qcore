import numpy as np
import pytest
from benchmarks.coverage13c import covariance,estimator,coverage,Z
from benchmarks.oracle13c import run


def test_rational_oracle(tmp_path,monkeypatch):
    monkeypatch.chdir(tmp_path)
    for row in run()["rows"]:
        w,se=estimator(row["assumed"],row["free"])
        np.testing.assert_allclose(w,row["weights"],atol=1e-13,rtol=0)
        assert se**2==pytest.approx(row["estimated"],rel=1e-13)
        assert w@covariance(row["rho"])@w==pytest.approx(row["actual"],abs=1e-15)


def test_coverage():
    assert coverage(Z,0,1)==pytest.approx(.95)
    assert coverage(0,0,0)==1
    assert coverage(0,.1,0)==0


@pytest.mark.parametrize("rho",[1,-1,None,True,float("nan"),1.1])
def test_invalid_correlation_for_cholesky(rho):
    with pytest.raises(ValueError):
        estimator(rho,True)
