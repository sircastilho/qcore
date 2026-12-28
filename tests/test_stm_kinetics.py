"""Synthetic analytical controls independent of both kinetics implementations."""

from math import exp, pi, sqrt

import pytest

from qcore_stm import discrete_rate, resistance_ohm

# Exact SI definitions. Compute the peak with joules and h, independently of eV constants.
E = 1.602176634e-19
H = 6.62607015e-34
KB = 1.380649e-23


def test_activationless_absolute_rate_si():
    peak = (2*pi*0.001*E)**2 / (H * sqrt(4*pi*0.4*E*KB*300))
    assert discrete_rate(0.001, -0.4, 0.4, 300) == pytest.approx(peak, rel=2e-8)


def test_coupling_and_temperature_scaling_at_peak():
    peak = discrete_rate(0.001, -0.5, 0.5, 300)
    assert discrete_rate(0, -0.5, 0.5, 300) == 0
    assert discrete_rate(0.002, -0.5, 0.5, 1200) == pytest.approx(2 * peak)


def test_inverted_region_symmetry():
    low = discrete_rate(0.002, -0.7, 0.5, 298)
    high = discrete_rate(0.002, -0.3, 0.5, 298)
    assert low == pytest.approx(high)
    assert 0 < low < discrete_rate(0.002, -0.5, 0.5, 298)


@pytest.mark.parametrize("temperature", [260, 310, 400])
def test_forward_reverse_detailed_balance(temperature):
    up = discrete_rate(0.001, 0.1, 0.4, temperature)
    down = discrete_rate(0.001, -0.1, 0.4, temperature)
    assert up/down == pytest.approx(exp(-0.1*E/(KB*temperature)), rel=2e-8)


@pytest.mark.parametrize("index", range(4))
@pytest.mark.parametrize("bad", [float("nan"), float("inf"), -float("inf")])
def test_invalid_kinetic_arguments(index, bad):
    args = [0.001, -0.1, 0.4, 300]
    args[index] = bad
    with pytest.raises(ValueError):
        discrete_rate(*args)


@pytest.mark.parametrize("index", [2, 3])
@pytest.mark.parametrize("bad", [0, -1])
def test_positive_lambda_temperature_required(index, bad):
    args = [0.001, -0.1, 0.4, 300]
    args[index] = bad
    with pytest.raises(ValueError):
        discrete_rate(*args)


def test_resistance_from_known_current_and_voltage():
    assert resistance_ohm(2e-9 / 0.1) == pytest.approx(50e6)


@pytest.mark.parametrize("bad", [0, -1, float("nan"), float("inf"), -float("inf")])
def test_invalid_positive_conductance_domain(bad):
    with pytest.raises(ValueError):
        resistance_ohm(bad)
