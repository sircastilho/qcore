"""Independent cell oracle and boundary/policy tests."""

from collections import Counter
from fractions import Fraction
from itertools import product
from random import Random

import pytest

from benchmarks.task_01_reference import Atom, expand, overlap, partition


def scan_cell(coordinate, bounds, shape):
    """Scan cross-multiplied inequalities with no constructed edges or quotient."""
    result = []
    for value, (lower, upper), size in zip(coordinate, bounds, shape, strict=True):
        span = Fraction(upper) - Fraction(lower)
        offset = size * (Fraction(value) - Fraction(lower))
        matches = [
            i
            for i in range(size)
            if span * i <= offset
            and (offset < span * (i + 1) or i + 1 == size and offset == span * size)
        ]
        assert len(matches) == 1
        result.extend(matches)
    return tuple(result)


@pytest.mark.parametrize(
    "shape", [(1, 1, 1), (5, 5, 1), (2, 5, 3), (3, 3, 3), (7, 2, 4)]
)
def test_reference_agrees_with_cross_multiplied_oracle(shape):
    endpoints = ((-2, 4), (-9, -1), (5, 8))
    rng = Random(202601)
    points = list(product(*endpoints))
    points.extend(
        tuple(Fraction(a) + Fraction(rng.randint(0, 32) * (b - a), 32) for a, b in endpoints)
        for _ in range(100)
    )
    points.extend(
        tuple(Fraction(a) + Fraction((b - a) * index, n) for (a, b), index, n in zip(
            endpoints, plane, shape, strict=True
        ))
        for plane in product(*(range(n + 1) for n in shape))
    )
    atoms = [Atom(i, i, xyz) for i, xyz in enumerate(points)]
    edges = partition(atoms, endpoints, shape)
    arithmetic = partition(atoms, endpoints, shape, method="arithmetic")
    assert edges == arithmetic == partition(atoms, endpoints, shape)
    assert tuple(edges) == tuple(product(*(range(n) for n in shape)))
    actual = {atom.atom_id: index for index, group in edges.items() for atom in group}
    assert actual == {i: scan_cell(point, endpoints, shape) for i, point in enumerate(points)}
    assert Counter(atom.atom_id for group in edges.values() for atom in group) == Counter(range(len(atoms)))


@pytest.mark.parametrize(
    ("policy", "shape", "owner"),
    [
        ("preserve", (2, 3, 4), (1, 2, 3)),
        ("collapse", (1, 1, 1), (0, 0, 0)),
        ("reject", (1, 1, 1), (0, 0, 0)),
    ],
)
def test_singleton_policies_have_explicit_shape_and_owner(policy, shape, owner):
    item = Atom(1, 1, (4, 2, 1))
    cells = partition([item], ((4, 4), (2, 2), (1, 1)), shape, degenerate=policy)
    assert tuple(cells) == tuple(product(*(range(n) for n in shape)))
    assert [index for index, group in cells.items() if group] == [owner]
    assert cells[owner] == (item,)


def test_reject_policy_disallows_multiple_subdivisions_on_degenerate_axes():
    with pytest.raises(ValueError):
        partition([], ((0, 0), (0, 1), (0, 1)), (2, 1, 1), degenerate="reject")


@pytest.mark.parametrize("value", [float("nan"), float("inf"), -float("inf"), -0.1, 2.001])
def test_reference_rejects_invalid_coordinates_without_clipping(value):
    with pytest.raises(ValueError):
        partition([Atom(1, 1, (value, 1, 1))], ((0, 2),) * 3, (2, 2, 2))


@pytest.mark.parametrize("shape", [(0, 1, 1), (-1, 1, 1), (1.5, 1, 1), (True, 1, 1)])
def test_reference_rejects_invalid_subdivisions(shape):
    with pytest.raises(ValueError):
        partition([], ((0, 2),) * 3, shape)


def test_reference_rejects_duplicate_atom_identities_before_accounting():
    with pytest.raises(ValueError, match="Duplicate"):
        partition([Atom(1, 1, (0, 0, 0)), Atom(1, 2, (1, 1, 1))], ((0, 2),) * 3, (2, 2, 2))


def test_reference_reports_empty_cells_and_undefined_empty_overlap():
    cells = partition([], ((0, 1),) * 3, (2, 1, 1))
    expanded = expand([], cells)
    assert cells == expanded == {(0, 0, 0): (), (1, 0, 0): ()}
    assert overlap(cells, expanded) == {
        "atom_multiplicity": {},
        "residue_multiplicity": {},
        "expansion_factor": None,
        "adjacent_jaccard": {((0, 0, 0), (1, 0, 0)): None},
    }
