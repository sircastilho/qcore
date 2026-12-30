"""Independent dyadic enumeration of joint gain support for TASK 13K."""
from itertools import product
from math import nextafter

import pytest

from benchmarks.gain13k import compare


@pytest.mark.parametrize("left,right,shared", list(product(("small", "large"), ("small", "large"), (False, True))))
def test_gain_enumeration(left, right, shared):
    # Powers of two put every peak and feasible range endpoint on this grid.
    # Independent equalities can always be realized at an overlap endpoint.
    signals = (0., .125, .25, .5, 1., 2., 4.)
    for gain in ((.25, 2.), (.5, 1.), (.75, 1.25), (1., 1.), (1.5, 2.)):
        ticks = [k / 8 for k in range(int(8 * gain[0]), int(8 * gain[1]) + 1)]
        pairs = list(zip(ticks, ticks) if shared else product(ticks, repeat=2))
        for a, b in product(signals, repeat=2):
            expected = set()
            for u, v in pairs:
                x, y = u * a, v * b
                if x > 1 or y > 1:
                    continue
                if (x == 0 and left == "large") or (y == 0 and right == "large"):
                    continue
                # Both width branches meet at 1 in this monotonic order coordinate.
                p = x if left == "small" else 2 - x
                q = y if right == "small" else 2 - y
                expected.add("<" if p < q else ">" if p > q else "=")
            assert compare(a, b, gain, left, right, shared) == expected, (a, b, gain)


def test_rounded_peak_is_unsupported():
    # (1 + 2^-52)(1 - 2^-53) exceeds one despite rounding to one.
    a = nextafter(1., 2.)
    g = nextafter(1., 0.)
    assert a * g == 1.
    for shared in (True, False):
        assert compare(a, .5, (g, g), "small", "small", shared) == set()
