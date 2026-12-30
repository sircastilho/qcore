"""Independent representative-point oracle for attainable paired width comparisons."""
from fractions import Fraction
from itertools import product
from math import nextafter

import pytest

from benchmarks.orders13j import orders


def representatives(a, b):
    # Split both normalized supports on the same grid. Two exact interior points
    # per open segment realize both strict orders, even between adjacent floats.
    cuts = sorted(map(Fraction, {0., 1., *a, *b}))
    samples = set(cuts)
    for lo, hi in zip(cuts, cuts[1:]):
        samples.update(((2 * lo + hi) / 3, (lo + 2 * hi) / 3))
    return [x for x in samples if 0 <= x <= 1]


def rank(x, branch):
    # Continuous order coordinate: increase to the shared peak and then reverse.
    return x if branch == "small" else 2 - x


@pytest.mark.parametrize("left,right", tuple(product(("small", "large"), repeat=2)))
def test_attainable_width_orders(left, right):
    near = nextafter(.5, 1.)
    top = nextafter(1., 0.)
    tiny = nextafter(0., 1.)
    intervals = [
        (-1., -.1), (-1., 0.), (0., 0.), (0., tiny), (tiny, tiny),
        (0., .5), (.5, .5), (.5, near), (near, near), (near, top),
        (top, top), (top, 1.), (1., 1.), (1., 2.), (1.1, 2.), (-1., 2.),
    ]
    for a, b in product(intervals, repeat=2):
        points = representatives(a, b)

        def widths(bounds, branch):
            return [rank(x, branch) for x in points if bounds[0] <= x <= bounds[1]
                    and (x > 0 or branch == "small")]

        expected = {"<" if x < y else ">" if x > y else "="
                    for x, y in product(widths(a, left), widths(b, right))}
        assert orders(a, b, left, right) == expected, (a, b, left, right)


def test_shared_label_constraint():
    from benchmarks.orders13j import summarize
    result = summarize((.5,.5),(.5,.5))
    assert result["shared"] == ["="]
    assert result["unrestricted"] == ["<","=",">"]


@pytest.mark.parametrize("a,label", [((.2,.1),"small"),((0.,float("nan")),"large"),
                                      ((False,.5),"small"),((.1,.2),"unknown")])
def test_invalid(a,label):
    with pytest.raises(ValueError):
        orders(a,(.5,.6),label,"small")
