"""Independent forward-membership checks for the synthetic interval inversion."""
from fractions import Fraction

import pytest

from benchmarks.interval13i import branches


def transmission(width):
    tip = Fraction(24, 100)
    detuning = Fraction(35, 100)
    return tip * width / (detuning**2 + (tip + width)**2 / 4)


@pytest.mark.parametrize("lo,hi", [
    (-1., -.01), (-.1, 0.), (0., 0.), (-1., .2), (0., 1.5),
    (.01, .7), (.5, .5), (.8, .99), (.999999, 1.), (.9, 1.1),
    (1., 1.), (1., 1.5), (1.001, 2.),
])
def test_forward_membership(lo, hi):
    ranges = branches(lo, hi)
    peak = Fraction(74, 100)
    maximum = transmission(peak)
    samples = [Fraction(i, 100) for i in range(301)]
    samples += [Fraction(10)**i for i in (-8, -4, 1, 2, 4, 8)]
    samples += [peak + Fraction(i, 10000) for i in range(-30, 31)]
    for width in samples:
        supported = lo <= transmission(width) / maximum <= hi
        for name, side in (("small", width <= peak), ("large", width >= peak)):
            interval = ranges[name]
            inside = (interval is not None and interval[0] <= float(width)
                      and (interval[1] is None or float(width) <= interval[1]))
            assert inside == (supported and side), (width, name, interval)
