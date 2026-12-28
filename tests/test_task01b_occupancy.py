"""Closed-form checks for the separate TASK 01B occupancy candidate."""

import math

import pytest

from benchmarks.task_01b_occupancy import (
    SPACINGS, Sphere, analytic_cases, equal_sphere_overlap, estimate, evaluate,
)


@pytest.mark.parametrize("name", analytic_cases())
def test_against_closed_form(name):
    case = analytic_cases()[name]
    coarse = estimate(case.bounds, case.spheres, SPACINGS[0])
    fine = estimate(case.bounds, case.spheres, SPACINGS[-1])
    if name == "zero_volume":
        assert fine.union_volume == fine.additive_volume == 0
        assert fine.union_fraction is None
        assert fine.voxel_count == 0
    elif name in {"empty", "covering_baseline_cube"}:
        assert coarse.union_volume == fine.union_volume == case.union_volume
        assert coarse.additive_volume == fine.additive_volume == case.additive_volume
        assert fine.union_fraction == case.union_volume / fine.cell_volume
    else:
        assert 0 <= fine.union_fraction <= 1
        assert fine.union_volume <= fine.cell_volume
        assert fine.additive_volume >= fine.union_volume
        assert fine.union_volume == pytest.approx(case.union_volume, abs=0.0025)
        assert fine.additive_volume == pytest.approx(case.additive_volume, abs=0.0025)
        assert abs(fine.union_volume - case.union_volume) < abs(coarse.union_volume - case.union_volume)


def test_covering_cube_uses_terminal_partial_voxel_weights():
    case = analytic_cases()["covering_baseline_cube"]
    clipped = estimate(case.bounds, case.spheres, 0.5)
    assert clipped.voxel_count == 8
    assert clipped.union_volume == (0.5 + 0.25)**3
    observed = evaluate()["baseline_reconstruction"]
    assert observed["occupied_volume"] == 1.0
    assert observed["reported_fraction"] == pytest.approx(2.3703703703703702)


def test_partial_coverage_with_noninteger_resolution_uses_clipped_centers():
    bounds = ((0.0, 0.75),) * 3
    # This small sphere contains exactly the center of the terminal corner voxel.
    sphere = Sphere((0.625, 0.625, 0.625), 0.02)
    clipped = estimate(bounds, [sphere], 0.5)
    assert clipped.union_volume == pytest.approx(0.25**3)
    assert 0 < clipped.union_fraction < 1


def test_additive_intersections_count_overlaps_separately():
    bounds = ((0.0, 1.0),) * 3
    sphere = Sphere((0.5, 0.5, 0.5), 2.0)
    result = estimate(bounds, [sphere, sphere], 0.3)
    assert result.union_volume == result.cell_volume == 1.0
    assert result.union_fraction == 1.0
    assert result.additive_volume == 2.0
    assert equal_sphere_overlap(1.0, 0.0) == pytest.approx(4 * math.pi / 3)
    assert equal_sphere_overlap(1.0, 2.0) == 0.0


@pytest.mark.parametrize("bad_spacing", [0.0, -1.0, math.inf, math.nan])
def test_invalid_voxel_spacing(bad_spacing):
    with pytest.raises(ValueError, match="spacing"):
        estimate(((0.0, 1.0),) * 3, [], bad_spacing)


def test_invalid_bounds_and_sphere():
    with pytest.raises(ValueError, match="ordered"):
        estimate(((1.0, 0.0),) * 3, [], 1.0)
    with pytest.raises(ValueError, match="radius"):
        estimate(((0.0, 1.0),) * 3, [Sphere((0.0, 0.0, 0.0), 0.0)], 1.0)
