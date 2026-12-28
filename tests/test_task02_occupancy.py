"""Cross-check the isolated adaptive estimator against analytic fixture values."""
import pytest

from benchmarks.task_01b_occupancy import Sphere, analytic_cases
from benchmarks.task_02_occupancy import integrate, workloads


@pytest.mark.parametrize("name", list(analytic_cases()))
def test_adaptive_brackets_closed_form(name):
    case = analytic_cases()[name]
    result = integrate(case.bounds, case.spheres, max_boxes=1025)
    assert result.union_lower - 1e-12 <= case.union_volume <= result.union_upper + 1e-12
    assert result.additive_lower - 1e-12 <= case.additive_volume <= result.additive_upper + 1e-12
    assert result.union_lower <= result.union_volume <= result.union_upper
    assert result.additive_lower <= result.additive_volume <= result.additive_upper
    assert result.boxes <= 1025
    if result.cell_volume == 0:
        assert result.union_fraction is None
    else:
        assert 0 <= result.union_fraction <= 1


def test_external_sphere_center_contributes_to_planar_cap():
    case = analytic_cases()["planar_cap"]
    assert case.spheres[0].center[0] < case.bounds[0][0]
    result = integrate(case.bounds, case.spheres, max_boxes=513)
    assert result.candidate_spheres == 1
    assert result.union_volume > 0


def test_index_filters_far_external_centers_and_preserves_local_dimers():
    bounds, spheres, exact, _ = workloads()["synthetic_dimers_54"]
    result = integrate(bounds, spheres, max_boxes=513)
    assert len(spheres) == 310
    assert result.candidate_spheres == 54
    assert result.union_lower <= exact <= result.union_upper


def test_declared_budget_bounds_work_and_reports_unresolved_error():
    case = analytic_cases()["overlap"]
    result = integrate(case.bounds, case.spheres, absolute_tolerance=0, relative_tolerance=0,
                       max_boxes=99, max_checks=16)
    assert result.boxes == 1
    assert result.sphere_box_checks == 2
    assert result.stop_reason == "resource_limit"
    assert result.union_upper > result.union_lower
    with pytest.raises(ValueError, match="initial candidate"):
        integrate(case.bounds, case.spheres, max_checks=1)


def test_additive_estimate_counts_overlapping_spheres_independently():
    bounds = ((0.0, 1.0),) * 3
    sphere = Sphere((0.5, 0.5, 0.5), 2.0)
    result = integrate(bounds, (sphere, sphere))
    assert result.union_volume == result.union_fraction == 1.0
    assert result.additive_volume == 2.0


@pytest.mark.parametrize("options", [{"absolute_tolerance": -1}, {"relative_tolerance": float("nan")},
                                     {"max_boxes": 0}, {"max_checks": True}])
def test_invalid_controls_are_rejected(options):
    with pytest.raises(ValueError):
        integrate(((0.0, 1.0),) * 3, (), **options)
