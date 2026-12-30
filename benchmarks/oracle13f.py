"""Synthetic TASK 13F reference at 300 K using standardized Gaussian coordinates."""
from math import erfc, exp, isfinite, log, pi, sqrt

from scipy.integrate import quad
from scipy.special import expit

THERMAL_EV = 300 * 1.380649e-23 / 1.602176634e-19


def factors(lam, d):
    """Return normalized reduction and oxidation factors for lambda and redox offset in eV."""
    if not isfinite(lam) or lam <= 0 or not isfinite(d):
        raise ValueError("Require positive finite lambda and finite offset")
    sigma = sqrt(2 * lam * THERMAL_EV)
    limit = 12.
    # The logistic weight cannot exceed one, so this bounds both omitted tails.
    tail_bound = erfc(limit / sqrt(2))

    def integral(sign):
        center = d + sign * lam

        def kernel(z):
            energy = center + sigma * z
            return exp(-z * z / 2) * expit(-sign * energy / THERMAL_EV) / sqrt(2 * pi)

        value, error = quad(kernel, -limit, limit, points=[0., -center / sigma],
                            epsrel=2e-13, epsabs=0.)
        if value <= 0 or error + tail_bound > 1e-11 * value:
            raise ArithmeticError("Unresolved standardized integral")
        return value

    return integral(1), integral(-1)


if __name__ == "__main__":
    print("Absolute omitted tail bound", erfc(12 / sqrt(2)))
    for reorganization in (.02, .6, 2.):
        red, ox = factors(reorganization, .1)
        residual = abs(log(red / ox) + .1 / THERMAL_EV)
        print(reorganization, red, ox, residual)
        assert residual < 1e-12
