"""Independent high-precision linear conductance inversion for synthetic 13G."""
from decimal import Decimal, localcontext
from math import inf, isfinite, nextafter

A = Decimal.from_float(.24)
D = Decimal.from_float(.35)


def _constants():
    return 2 * Decimal("1.602176634e-19")**2 / Decimal("6.62607015e-34"), A*A + 4*D*D


def peak():
    """Rounded peak conductance (S). Rounding may put it outside the exact domain."""
    with localcontext() as context:
        context.prec = 100
        quantum, product = _constants()
        return float(2 * quantum * A / (A + product.sqrt()))


def roots(g):
    """Widths (eV) for represented S. None indicates absent or unrepresentable roots."""
    if not isfinite(g) or g < 0:
        return None, None
    if g == 0:
        return 0., None
    with localcontext() as context:
        context.prec = 100
        quantum, product = _constants()
        midpoint = A * (2 * quantum / Decimal.from_float(float(g)) - 1)
        if midpoint < product.sqrt():
            return None, None
        large = midpoint + (midpoint**2 - product).sqrt()
        small = float(product / large)
        return small if small > 0 else None, float(large) if isfinite(float(large)) else None


if __name__ == "__main__":
    top = peak()
    assert roots(nextafter(top, inf)) == (None, None)
    for signal in (3.5e-9, top / 2, nextafter(top, 0.), top):
        pair = roots(signal)
        print(signal, pair)
        if signal != top:
            assert 0 < pair[0] < pair[1]
        for width in pair:
            if width is not None:
                forward = float(_constants()[0]) * .24 * width / (.35**2 + (.24 + width)**2 / 4)
                assert abs(forward / signal - 1) < 1e-15
