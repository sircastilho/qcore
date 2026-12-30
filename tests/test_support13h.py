"""Independent strict support and synthetic unit provenance."""
from decimal import Decimal
import pytest
from benchmarks.oracle13h import allowed
from benchmarks.support13h import audit, limit, grid, UNITS, DETUNINGS


@pytest.mark.parametrize("unit",UNITS)
def test_support(unit):
    for d in DETUNINGS:
        bound = limit(unit,d)
        assert bound == limit(unit,-d)
        states = []
        for x in grid(unit,d).flat:
            states.append(allowed(float(x),unit,d))
            assert states[-1] == (Decimal.from_float(float(x)) < bound)
            assert states[-1] == allowed(float(x),unit,-d)
        assert states[0] and not states[-1] and states == sorted(states,reverse=True)


@pytest.mark.parametrize("unit",UNITS)
def test_diagnostic(unit):
    pytest.importorskip("landauer_marcus")
    for d in DETUNINGS:
        rows = audit(unit,d)
        assert rows[0]["solver"] and not rows[-1]["solver"]
        for r in rows:
            assert r["conversion_flip"] == (r["source"] != r["scaled"])
            assert r["solver_difference"] == (r["solver"] != r["scaled"])
            if unit == "S":
                assert r["source_hex"] == r["si_hex"]
        if unit == "uS" and d in (.1,1.):
            assert not rows[16]["source"] and rows[16]["scaled"]
