from math import exp, log
import pytest
from benchmarks.heterogeneous11j import shares


def test_constant_beta_even_after_underflow():
    a=shares([.02,.01],[0,0],[10,10],0)
    b=shares([.02,.01],[0,0],[10,10],200)
    assert b["fractions"] == pytest.approx(a["fractions"])
    assert b["log_total_nm2"]-a["log_total_nm2"] == pytest.approx(-2000)


def test_unequal_beta_exact_crossing_and_reversal():
    for lift in (0,log(2)/15,.1):
        p=shares([.02,.01],[0,0],[20,5],lift)["fractions"][0]
        assert p == pytest.approx(2/(2+exp(15*lift)))
    assert p<.5


@pytest.mark.parametrize("beta", [[5],[5,-1],[float("nan"),5]])
def test_invalid_coefficients(beta):
    with pytest.raises(ValueError):
        shares([.02,.01],[0,0],beta,.1)


@pytest.mark.parametrize("gap,lift", [([0.,.1],1e16),([1e16,1e16],0.),([1e16,1e16],1e16)])
def test_extreme_common_attenuation(gap,lift):
    result=shares([.02,.01],gap,[10.,10.],lift)
    ratio=.5*exp(-10*(gap[1]-gap[0]))
    assert result["fractions"] == pytest.approx([1/(1+ratio),ratio/(1+ratio)])
    assert result["effective"] == pytest.approx((1+ratio)**2/(1+ratio**2))


def test_zero_beta_extreme_gap_and_lift():
    result=shares([2.,1.],[1e308]*2,[0.,0.],1e308)
    assert result["fractions"] == pytest.approx([2/3,1/3])
    assert result["log_total_nm2"] == pytest.approx(log(3))
