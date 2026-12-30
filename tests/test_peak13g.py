"""Separate exact represented-input inversion from the backend roundoff band."""
import numpy as np
import pytest
from benchmarks.peak13g import samples, run
from benchmarks.oracle13g import roots, peak


def test_exact_ceiling():
    a,b = roots(peak())
    assert a < .74 < b
    assert roots(np.nextafter(peak(),np.inf)) == (None,None)
    assert roots(0.) == (0.,None)
    assert roots(-peak()) == (None,None)


@pytest.fixture(scope="module")
def rows():
    pytest.importorskip("landauer_marcus")
    return run()


def test_invariants(rows):
    for i,g in enumerate(samples().flat):
        small,large = rows[i],rows[10+i]
        if i != 7:
            assert not small["mismatch"] and not large["mismatch"]
        if small["expected"] and large["expected"]:
            assert small["width_eV"] <= large["width_eV"]
            assert abs(small["width_eV"]*large["width_eV"]-.74**2) < 1e-15
            for row in (small,large):
                assert abs(row["forward_error_S"]/g) < 2e-15
                if i < 5:
                    assert abs(row["relative_error"]) < 1e-11


@pytest.mark.xfail(strict=True,reason="QC-029 optional backend permits a roundoff band above the exact peak")
def test_strict_support(rows):
    assert not any(row["mismatch"] for row in rows)


@pytest.mark.xfail(strict=True,reason="QC-029 optional backend merges distinct roots at rounded peak")
def test_distinct_widths(rows):
    assert rows[6]["width_eV"] < rows[16]["width_eV"]
