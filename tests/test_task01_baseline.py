"""Characterize geometric behavior of the original entry points."""

from collections import Counter
from itertools import product

import pytest

import qcore
import qcore_alpha
import qcore_studio


def bounds(x=(-1.0, 1.0), y=(0.0, 1.0), z=(0.0, 1.0)):
    return dict(x=x, y=y, z=z)


def atom(serial, xyz, **identity):
    return qcore.Atomo(
        serial,
        "CA",
        "GLY",
        identity.pop("chain", "A"),
        identity.pop("sequence", 1),
        *xyz,
        1.0,
        "C",
        **identity,
    )


def baseline_cells(module, atoms, limits, shape, *, expanded=False):
    return {
        (grid.i, grid.j, grid.k): tuple(
            module.buscar_aminoacidos_no_grid(atoms, grid, expanded)[0]
        )
        for grid in module.calcular_grids(limits, *shape)
    }


def owner_ids(cells, item):
    return tuple(index for index, members in cells.items() if item in members)


@pytest.mark.parametrize("module", [qcore, qcore_studio, qcore_alpha])
def test_five_by_five_by_one_cell_cardinality_independent_of_population(module):
    geometry = baseline_cells(module, [], bounds(), (5, 5, 1))
    assert tuple(geometry) == tuple(product(range(5), range(5), range(1)))
    assert all(not members for members in geometry.values())


@pytest.mark.parametrize("module", [qcore, qcore_studio])
def test_modern_lattice_conserves_individual_atoms_at_edges_and_corners(module):
    points = product((-1, -0.5, 0, 0.5, 1), (0, 0.5, 1), (0, 0.5, 1))
    atoms = [atom(i, xyz) for i, xyz in enumerate(points)]
    cells = baseline_cells(module, atoms, bounds(), (4, 2, 2))
    actual = Counter(item.id for members in cells.values() for item in members)
    assert actual == Counter(item.id for item in atoms)
    for item in atoms:
        expected_x = min(3, int(2 * (item.x + 1)))
        assert owner_ids(cells, item) == (
            (expected_x, min(1, int(2 * item.y)), min(1, int(2 * item.z))),
        )


@pytest.mark.xfail(strict=True, reason="Alpha includes both sides of an internal face")
def test_alpha_internal_face_should_have_one_owner():
    item = atom(1, (0, 0.5, 0.5))
    cells = baseline_cells(qcore_alpha, [item], bounds(), (2, 1, 1))
    assert len(owner_ids(cells, item)) == 1


@pytest.mark.xfail(strict=True, reason="Alpha's computed maximum can round below the true bound")
def test_alpha_should_include_true_global_maximum():
    item = atom(1, (0.2, 0.5, 0.5))
    cells = baseline_cells(qcore_alpha, [item], bounds(x=(-1, 0.2)), (3, 1, 1))
    assert owner_ids(cells, item) == ((2, 0, 0),)


@pytest.mark.parametrize("module", [qcore, qcore_studio])
@pytest.mark.parametrize("shape", [(1, 1, 1), (3, 1, 1), (3, 4, 2)])
def test_modern_degenerate_axes_preserve_shape_and_assign_last_index(module, shape):
    item = atom(1, (0, 0, 0))
    cells = baseline_cells(module, [item], bounds((0, 0), (0, 0), (0, 0)), shape)
    assert owner_ids(cells, item) == (tuple(extent - 1 for extent in shape),)


def test_physical_grid_degenerate_volume_requires_explicit_handling():
    item = atom(1, (0, 0, 0))
    limits = bounds((0, 0), (0, 0), (0, 0))
    try:
        stats = qcore._compute_physical_grid_stats([item], limits, 1, 1, 1, 0.5)
    except ValueError:
        return
    assert stats[(0, 0, 0)]["vdw_occupancy_fraction"] is None


def test_zero_subdivision_should_be_rejected_at_builder_boundary():
    with pytest.raises(ValueError):
        qcore.calcular_grids(bounds(), 0, 1, 1)
