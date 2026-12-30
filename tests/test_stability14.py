"""Independent target-set robustness checks via finite events and level sets."""
from itertools import product

import numpy as np
import pytest

from qcore_stability import assess


def test_common_mass_is_not_pairwise_overlap():
    mass = np.zeros((3, 4, 16))
    # Distinct tied sets and the unreachable set are separate outcomes.
    mass[:, 0, [0, 3, 15]] = [[.5, .5, 0], [.5, 0, .5], [0, .5, .5]]
    mass[:, 1, 0] = 1
    mass[:, 2:, 1] = 1
    mass[1, 2] = np.nan
    mass[:, 3] = np.nan
    before = mass.copy()
    result = assess(mass)
    np.testing.assert_array_equal(mass, before)
    np.testing.assert_array_equal(result["valid"], [True, True, False, False])
    np.testing.assert_allclose(result["common"], [0., 1., np.nan, np.nan])
    np.testing.assert_allclose(result["diameter"], [.5, 0., np.nan, np.nan])


def test_event_supremum_and_integer_level_sets():
    rng = np.random.default_rng(1401)
    counts = rng.multinomial(64, np.full(7, 1/7), size=(5, 23))
    # Maximize probability range over all events, including the empty set.
    events = np.array(list(product((0, 1), repeat=7)))
    totals = counts @ events.T
    diameter = np.ptp(totals, axis=0).max(axis=1) / 64
    common = sum((counts >= n).all(axis=0).sum(axis=1) for n in range(1, 65)) / 64
    mass = np.zeros((5, 23, 16))
    mass[:, :, [0, 1, 2, 5, 6, 14, 15]] = counts / 64
    for data in (mass, mass[::-1, :, ::-1], mass[[2, 0, 2, 4, 1, 3]]):
        result = assess(data)
        assert np.all(result["valid"])
        np.testing.assert_allclose(result["diameter"], diameter, rtol=0, atol=1e-14)
        np.testing.assert_allclose(result["common"], common, rtol=0, atol=1e-14)
    assert np.all(diameter + common <= 1)


@pytest.mark.parametrize("value", [np.inf, np.nan, -.1, .1])
def test_invalid_mass_even_when_other_scenario_missing(value):
    mass = np.full((2, 1, 16), np.nan)
    mass[0] = 0
    mass[0, 0, 0] = 1
    mass[0, 0, 1] = value
    with pytest.raises(ValueError):
        assess(mass)


def test_lateral_control_excludes_edges_and_missing_neighbors():
    from qcore_stability import axial_neighbors
    p = np.zeros((1,5,5,16))
    p[...,1] = 1.
    p[:,1,1] = np.nan
    maps = axial_neighbors(p)
    assert maps.shape == (5,5,5,16)
    valid = assess(maps.reshape(5,25,16))["valid"].reshape(5,5)
    assert valid.sum() == 6
    assert not valid[0].any() and not valid[:,0].any()
    assert not valid[1,2] and not valid[2,1] and valid[2,2]
