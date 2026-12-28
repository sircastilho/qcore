"""Floating-point sensitivity of geometric assignment."""

from math import floor

import numpy as np
import pytest

import qcore
from benchmarks.task_01_reference import Atom, partition
from benchmarks.task_01b_baseline import load
from test_task01_baseline import atom, baseline_cells, bounds, owner_ids


def test_internal_nextafter_changes_exact_ownership_but_not_baseline_ownership():
    limits = ((-1, 1), (0, 1), (0, 1))
    points = [float(np.nextafter(0.0, -1.0)), 0.0, float(np.nextafter(0.0, 1.0))]
    atoms = [Atom(i, i, (x, 0.5, 0.5)) for i, x in enumerate(points)]
    exact = partition(atoms, limits, (2, 1, 1))
    assert tuple(tuple(a.atom_id for a in group) for group in exact.values()) == ((0,), (1, 2))
    probes = [atom(a.atom_id, a.xyz) for a in atoms]
    baseline = baseline_cells(load("qcore"), probes, bounds(), (2, 1, 1))
    corrected = baseline_cells(qcore, probes, bounds(), (2, 1, 1))
    assert tuple(tuple(a.id for a in group) for group in baseline.values()) == ((), (0, 1, 2))
    assert tuple(tuple(a.id for a in group) for group in corrected.values()) == ((0,), (1, 2))


def test_modern_should_reject_a_genuinely_outside_coordinate():
    item = atom(1, (float(np.nextafter(1.0, 2.0)), 0.5, 0.5))
    assert owner_ids(baseline_cells(load("qcore"), [item], bounds(), (2, 1, 1)), item)
    with pytest.raises(ValueError, match=r"(?i)outside|bound|domain"):
        baseline_cells(qcore, [item], bounds(), (2, 1, 1))


def test_naive_arithmetic_float_index_rounds_a_valid_left_neighbor_up():
    value = float(np.nextafter(1.0, 0.0))
    assert value < 1.0
    naive_index = floor((value - (-1.0)) / 2.0)
    assert naive_index == 1
    item = Atom(1, 1, (value, 0.5, 0.5))
    limits = ((-1, 3), (0, 1), (0, 1))
    assert partition([item], limits, (2, 1, 1), method="arithmetic")[(0, 0, 0)] == (item,)


@pytest.mark.parametrize(("scale", "offset"), [(1, 0), (2.0**-35, 0), (2.0**35, 0), (1, 2.0**40)])
def test_reference_is_invariant_for_exactly_representable_affine_fixtures(scale, offset):
    limits = ((offset - scale, offset + scale), (0, 1), (0, 1))
    atoms = tuple(Atom(i, i, (offset + scale * x, 0, 0)) for i, x in enumerate([-1.0, -0.5, 0, 0.5, 1]))
    groups = partition(atoms, limits, (2, 1, 1))
    assert tuple(tuple(a.atom_id for a in group) for group in groups.values()) == ((0, 1), (2, 3, 4))


def test_baseline_shifts_entire_valid_small_span_into_last_cell():
    scale = 2.0**-35
    limits = bounds(x=(-scale, scale))
    atoms = [atom(i, (x, 0.5, 0.5)) for i, x in enumerate([-scale, -scale / 2, 0, scale])]
    groups = baseline_cells(load("qcore"), atoms, limits, (2, 1, 1))
    assert tuple(tuple(a.id for a in group) for group in groups.values()) == ((), (0, 1, 2, 3))
    corrected = baseline_cells(qcore, atoms, limits, (2, 1, 1))
    assert tuple(tuple(a.id for a in group) for group in corrected.values()) == ((0, 1), (2, 3))


def test_corrected_ownership_is_invariant_where_the_baseline_changed_after_translation():
    offset = 2.0**24
    displacement = -(2.0**-29)
    assert offset + displacement - offset == displacement
    assert offset - 1e-9 == offset + displacement
    original = atom(1, (displacement, 0.5, 0.5))
    translated = atom(1, (offset + displacement, 0.5, 0.5))
    original_cells = baseline_cells(load("qcore"), [original], bounds(), (2, 1, 1))
    translated_limits = bounds(x=(offset - 1, offset + 1))
    translated_cells = baseline_cells(load("qcore"), [translated], translated_limits, (2, 1, 1))
    corrected = baseline_cells(qcore, [translated], translated_limits, (2, 1, 1))
    assert owner_ids(corrected, translated) == ((0, 0, 0),)
    assert owner_ids(original_cells, original) == ((0, 0, 0),)
    assert owner_ids(translated_cells, translated) == ((1, 0, 0),)


def test_shifted_boundary_changes_membership_for_an_entire_residue():
    threshold = -1e-9
    trigger_left = atom(1, (float(np.nextafter(threshold, -1.0)), 0.5, 0.5))
    trigger_right = atom(1, (threshold, 0.5, 0.5))
    anchor = atom(2, (-0.5, 0.5, 0.5))
    left_only = baseline_cells(load("qcore"), [trigger_left, anchor], bounds(), (2, 1, 1), expanded=True)
    overlaps = baseline_cells(load("qcore"), [trigger_right, anchor], bounds(), (2, 1, 1), expanded=True)
    assert left_only[(1, 0, 0)] == ()
    assert overlaps[(1, 0, 0)] == (trigger_right, anchor)


def test_modern_should_conserve_atoms_inside_very_large_finite_bounds():
    item = atom(1, (0, 0.5, 0.5))
    limits = bounds(x=(-1e308, 1e308))
    with np.errstate(over="ignore", invalid="ignore"):
        groups = baseline_cells(qcore, [item], limits, (2, 1, 1))
    assert owner_ids(groups, item) == ((1, 0, 0),)
