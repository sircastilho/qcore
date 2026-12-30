import pytest
from benchmarks.edges11j import integral,cartesian,lens

@pytest.mark.parametrize("d",[.36,.49,.5195])
def test_lens(d):
    assert integral(d,.17,0)==pytest.approx(lens(d,.17),abs=1e-14)
    assert integral(d,.17,20)==pytest.approx(cartesian(d,.17,20),rel=1e-8)

@pytest.mark.parametrize("d",[0,.35,.53])
def test_no_external_lens(d):
    with pytest.raises(ValueError):
        integral(d,.17,0)
