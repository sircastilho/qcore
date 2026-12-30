"""Synthetic offset, sign, symmetry and thermal range checks."""
import numpy as np
import pytest
from benchmarks.balance13e import KB, HBAR, OFFSETS, TEMPS, sample
from benchmarks.oracle13e import factors


@pytest.mark.parametrize("t", TEMPS)
def test_oracle(t):
    for d in OFFSETS:
        red, ox = factors(d,t)
        assert abs(np.log(red/ox)+d/(KB*t)) < 1e-12
        np.testing.assert_allclose([ox,red],factors(-d,t),rtol=1e-12,atol=0)


@pytest.mark.parametrize("branch", ["small","large"])
def test_balance(branch):
    pytest.importorskip("landauer_marcus")
    for t in TEMPS:
        for d in OFFSETS:
            rates, width = sample(d,t,branch)
            assert abs(np.log(rates[0])-np.log(rates[1])+d/(KB*t)) < 1e-12
            np.testing.assert_allclose(rates*HBAR/width,factors(d,t),rtol=1e-11,atol=0)


def test_unresolved_tail():
    pytest.importorskip("landauer_marcus")
    with pytest.raises(ValueError,match="Unresolved directional rate"):
        sample(.4,5,"small")
