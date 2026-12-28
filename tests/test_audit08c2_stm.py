"""Signal type and SI conversion regression tests for the STM adapter."""
import numpy as np
import pytest

from benchmarks.stm_example import META, OPTIONS
from qcore_maps import load_map
from qcore_stm import rate_map


def evaluate(tmp_path, value, unit):
    path = tmp_path / "sample.npz"
    np.savez(path, g=np.asarray([[value]]))
    source = load_map(path, dict(META, unit=unit), key="g")
    return rate_map(source, selection=source.valid, branch="small", **OPTIONS)


@pytest.mark.parametrize("value,unit", [(np.float16(12), "nS"), (np.float32(12), "nS"),
                                        (12, "nS"), (.012, "uS"), (12e-9, "S")])
def test_signal_equivalence(tmp_path, value, unit):
    pytest.importorskip("landauer_marcus")
    result = evaluate(tmp_path, value, unit)
    assert result.conductance_S[0, 0] == pytest.approx(12e-9, rel=1e-12, abs=0)
    assert result.reduction_per_s[0, 0] == pytest.approx(68177476.45536, rel=1e-9)


def test_boolean_signal_rejected(tmp_path):
    with pytest.raises(ValueError):
        evaluate(tmp_path, True, "nS")
