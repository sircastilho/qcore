"""Independent equilibrium reference for synthetic TASK 13E offsets."""
from math import exp, isfinite, log, pi, sqrt

from scipy.integrate import quad
from scipy.special import expit

KB = 1.380649e-23 / 1.602176634e-19  # eV/K, SI defining constants
LAMBDA_EV = 0.60


def factors(d, T):
    """Dimensionless reduction and oxidation integrals, d = redox minus mu (eV), T in K."""
    if not isfinite(d) or not isfinite(T) or T <= 0:
        raise ValueError("Require finite offset and positive finite temperature")
    thermal = KB * T
    sigma = sqrt(2 * LAMBDA_EV * thermal)

    def directional(sign):
        # Split at the Fermi level. Evaluate vacancies directly to avoid cancellation.
        center = d + sign * LAMBDA_EV

        def kernel(energy):
            z = (energy - center) / sigma
            return exp(-0.5 * z * z) * expit(-sign * energy / thermal)

        total = 0.
        for lo, hi in ((-float("inf"), 0.), (0., float("inf"))):
            value, error = quad(kernel, lo, hi, epsabs=0, epsrel=2e-13)
            if value <= 0 or error > 1e-11 * value:
                raise ArithmeticError("Unresolved half-line integral")
            total += value
        return total / (sigma * sqrt(2 * pi))

    return directional(1), directional(-1)


if __name__ == "__main__":
    residuals = []
    for temperature in (200, 300, 400):
        for offset in (-.4, -.2, -.1, 0., .1, .2, .4):
            red, ox = factors(offset, temperature)
            assert 0 < red < 1 and 0 < ox < 1
            assert abs(red / factors(-offset, temperature)[1] - 1) < 1e-12
            residuals.append(abs(log(red / ox) + offset / (KB * temperature)))
    print("Maximum absolute log-balance residual", max(residuals))
    assert max(residuals) < 1e-12
