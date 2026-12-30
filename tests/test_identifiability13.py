import pytest
from benchmarks.identifiability13 import fit


@pytest.mark.parametrize("pitch,beta",[(.025,10.),(.05,5.)])
def test_pitch_ambiguity(pitch,beta):
    result = fit([0,2,7],[1,.5,-.75],pitch_nm=pitch)
    assert result == pytest.approx(dict(effective_log_intercept=1,beta_per_nm=beta))


@pytest.mark.parametrize("pitch",[None,0,-1,float("inf"),float("nan"),True])
def test_unsupported_pitch(pitch):
    with pytest.raises(ValueError):
        fit([0,1],[1,.75],pitch_nm=pitch)


@pytest.mark.parametrize("x,y",[([2,2],[3,4]),([1],[2]),([1,2],[1]),([1,2],[0,float("nan")])])
def test_invalid_design(x,y):
    with pytest.raises(ValueError):
        fit(x,y,pitch_nm=.1)
