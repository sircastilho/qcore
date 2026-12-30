import numpy as np
import pytest
from benchmarks.oracle13b import run
from benchmarks.calibration13b import fit_positive, uncertainty


def test_independent_reference(tmp_path,monkeypatch):
    monkeypatch.chdir(tmp_path)
    for row in run()["rows"]:
        out=uncertainty(row["n"],row["rho"])
        assert out["noise_variance"]==pytest.approx(row["variance_nm2_inv"],rel=1e-13,abs=0)
        assert out["mean"]==pytest.approx(10/.9975)
        assert out["total_variance"]>=out["scale_variance"]


@pytest.mark.parametrize("bad",[0,-1,np.nan,np.inf,False])
def test_invalid_signal(bad):
    with pytest.raises(ValueError):
        fit_positive([0,1],[1.,bad],.1)


def test_sign_and_index():
    x=np.arange(9)[::-1]
    y=np.exp(1-.25*x)
    assert fit_positive(x,y,.025)["beta_per_nm"]==pytest.approx(10)
    assert fit_positive(x,1/y,.025)["beta_per_nm"]==pytest.approx(-10)


@pytest.mark.parametrize("n,rho",[(1,0),(True,.5),(2,1.1),(9,-.1),(9,float("nan"))])
def test_invalid_design(n,rho):
    with pytest.raises(ValueError):
        uncertainty(n,rho)
