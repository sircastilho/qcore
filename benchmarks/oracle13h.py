"""Independent rational support check for the synthetic 13H conductance model."""
from fractions import Fraction
from math import isfinite, nextafter, inf

TIP = Fraction.from_float(.24)
G0 = 2 * Fraction("1.602176634e-19") ** 2 / Fraction("6.62607015e-34")
DIVISOR = {"S": 1, "uS": 10**6, "nS": 10**9}


def allowed(value, unit, detuning):
    """Test existence of a nonnegative real width using exact source-unit conversion."""
    if unit not in DIVISOR:
        raise ValueError("Expected S, uS or nS")
    if not isfinite(value) or value < 0 or not isfinite(detuning):
        return False
    if value == 0:
        return True
    g = Fraction.from_float(float(value)) / DIVISOR[unit]
    delta = Fraction.from_float(float(detuning))
    # g*b² + B*b + C = 0. Positive product requires a positive sum of roots.
    B = 2 * TIP * (g - 2 * G0)
    C = g * (TIP**2 + 4 * delta**2)
    return B < 0 and B**2 >= 4 * g * C


if __name__ == "__main__":
    for name, scale in DIVISOR.items():
        # At resonance, matching the tip width attains G0.
        top = float(G0 * scale)
        assert allowed(nextafter(top, 0.), name, 0.)
        assert allowed(top, name, 0.) == (Fraction(top) <= G0 * scale)
        assert not allowed(nextafter(top, inf), name, 0.)
        assert allowed(0., name, .35)
        assert not allowed(-1., name, .35)
        assert not allowed(inf, name, .35)
        print(name, top, allowed(top, name, 0.))
    assert allowed(3.7949837044230124e-05, "S", .35)
    assert not allowed(nextafter(3.7949837044230124e-05, inf), "S", -.35)
