"""Independent regression tests of the shared production grid via both entry points."""

from collections import Counter
from fractions import Fraction
from itertools import product
import json
import math
from random import Random
import sys
from types import SimpleNamespace

import numpy as np
import pytest

import qcore
import qcore_studio
from qcore_spatial import make_grid, partition_atoms, summarize_selections
from benchmarks.task_01_reference import Atom, partition

from test_task01_baseline import atom, baseline_cells, bounds, owner_ids


ENTRY_POINTS = [qcore, qcore_studio]
MINIMUM_SUBNORMAL = math.ulp(0.0)
LARGEST_FINITE = sys.float_info.max


def boundary_probes(start, stop, count):
    """Sample the rounded value and each adjacent float at every ideal edge."""
    low, high = Fraction(start), Fraction(stop)
    samples = set()
    for index in range(count + 1):
        rounded = float(low + index * (high - low) / count)
        samples.update((rounded, math.nextafter(rounded, -math.inf),
                        math.nextafter(rounded, math.inf)))
    return sorted(value for value in samples if start <= value <= stop)


@pytest.mark.parametrize("module", ENTRY_POINTS)
@pytest.mark.parametrize(
    ("limits", "shape"),
    [
        (((-LARGEST_FINITE, LARGEST_FINITE), (-1, 1), (0, 0)), (7, 3, 2)),
        (((-MINIMUM_SUBNORMAL, 3 * MINIMUM_SUBNORMAL), (2, 2), (3, 3)), (9, 1, 3)),
        (((1, math.nextafter(1, math.inf)), (-1, 1), (-2, 3)), (9, 3, 5)),
        (((1.0, 1.2), (-0.1, 0.8), (1e-21, 2e-21)), (6, 7, 3)),
        (((-1, 3), (-1, 1), (-1, 1)), (2, 7, 9)),
    ],
)
def test_boundary_neighbors_match_fraction_oracle_per_atom(module, limits, shape):
    samples = [boundary_probes(*axis, count) for axis, count in zip(limits, shape, strict=True)]
    generator = Random(120251)
    positions = list(dict.fromkeys([
        *product(*(axis for axis in limits)),
        *(tuple(generator.choice(axis) for axis in samples) for _ in range(90)),
        *(tuple(coordinate if changed == axis else limits[axis][0]
                for axis in range(3))
          for changed, sequence in enumerate(samples) for coordinate in sequence),
    ]))
    reference = partition(
        [Atom(index, index, point) for index, point in enumerate(positions)], limits, shape
    )
    candidates = [atom(index, position) for index, position in enumerate(positions)]
    actual = baseline_cells(module, candidates, bounds(*limits), shape)
    assert tuple(actual) == tuple(reference)
    assert all(
        [item.id for item in members] == [item.atom_id for item in reference[cell]]
        for cell, members in actual.items()
    )
    assert Counter(item.id for group in actual.values() for item in group) == Counter(
        item.id for item in candidates
    )


@pytest.mark.parametrize("module", ENTRY_POINTS)
@pytest.mark.parametrize("value", [0, -1, 1.25, True])
def test_invalid_subdivision_is_rejected(module, value):
    with pytest.raises(ValueError):
        module.calcular_grids(bounds(), value, 1, 1)


@pytest.mark.parametrize("module", ENTRY_POINTS)
@pytest.mark.parametrize("limits", [bounds(x=(1, 0)), bounds(x=(0, float("nan"))),
                                    bounds(y=(0, float("inf"))), {"x": (0, 1)}])
def test_invalid_bounds_rejected(module, limits):
    with pytest.raises(ValueError):
        module.calcular_grids(limits, 2, 1, 1)


@pytest.mark.parametrize("module", ENTRY_POINTS)
@pytest.mark.parametrize("value", [-2.0, 2.0, float("nan"), float("inf"), -float("inf")])
def test_nonfinite_or_outside_coordinate_is_rejected(module, value):
    with pytest.raises(ValueError):
        baseline_cells(module, [atom(1, (value, 0.5, 0.5))], bounds(), (2, 1, 1))


@pytest.mark.parametrize("module", ENTRY_POINTS)
def test_floating_numpy_coordinates_preserve_represented_ownership(module):
    probes = [
        atom(1, (np.nextafter(np.float32(0), np.float32(-1)), np.float32(0), 0)),
        atom(2, (np.float32(0), np.float32(0), 0)),
    ]
    actual = baseline_cells(module, probes, bounds(), (2, 1, 1))
    assert owner_ids(actual, probes[0]) == ((0, 0, 0),)
    assert owner_ids(actual, probes[1]) == ((1, 0, 0),)


@pytest.mark.parametrize("module", ENTRY_POINTS)
def test_changed_boundary_propagates_to_whole_residue_seeds(module):
    left_site = atom(1, (-0.75, 0, 0))
    just_left = atom(2, (math.nextafter(0.0, -math.inf), 0, 0))
    on_face = atom(3, (0, 0, 0), chain="B")
    other_residue = atom(4, (-0.5, 0, 0), chain="B")
    selected = [left_site, just_left, on_face, other_residue]
    geometry = baseline_cells(module, selected, bounds(), (2, 1, 1))
    chemistry = baseline_cells(module, selected, bounds(), (2, 1, 1), expanded=True)
    assert [[item.id for item in group] for group in geometry.values()] == [[1, 2, 4], [3]]
    assert [[item.id for item in group] for group in chemistry.values()] == [[1, 2, 3, 4], [3, 4]]


def test_entry_points_share_geometry_and_single_cell_selection():
    assert qcore.calcular_grids is qcore_studio.calcular_grids
    assert qcore.buscar_aminoacidos_no_grid is qcore_studio.buscar_aminoacidos_no_grid
    assert qcore.partition_atoms is qcore_studio.partition_atoms


def export_grid_csv(monkeypatch, module, items, target, *, expand, physical=False):
    import csv

    answers = ["N", "Y" if expand else "N", "2", "1", "1"]
    answers += ["Y", "1", "N", "0.5"] if physical else ["N"]
    answers += ["", "", "Y", str(target)]
    prompts = iter(answers)
    monkeypatch.setattr(module, "_safe_input", lambda _prompt: next(prompts))
    monkeypatch.setattr(module, "pymol_available", False)
    module.subdividir_estrutura_em_grids(items, "synthetic")
    assert next(prompts, None) is None
    with target.open(newline="", encoding="utf-8") as csv_file:
        return list(csv.DictReader(csv_file))


@pytest.mark.parametrize("module", ENTRY_POINTS)
@pytest.mark.parametrize("expand", [False, True])
def test_grid_cli_csv_keeps_geometry_and_chemistry_distinct(monkeypatch, tmp_path, module, expand):
    items = [atom(1, (-1, 0, 0)), atom(2, (1, 1, 1))]
    rows = export_grid_csv(monkeypatch, module, items, tmp_path / "grid.csv", expand=expand)
    assert [int(row["i"]) for row in rows] == [0, 1]
    assert [float(row["volume_A3"]) for row in rows] == [1, 1]
    assert [int(row["geometric_atoms"]) for row in rows] == [1, 1]
    assert [int(row["expanded_atoms"]) for row in rows] == [2, 2]
    assert [int(row["expanded_unique_residues"]) for row in rows] == [1, 1]
    assert [float(row["expanded_xmax"]) for row in rows] == [1, 1]
    assert [float(row["expanded_xmin"]) for row in rows] == [-1, -1]
    assert [float(row["expansion_factor"]) for row in rows] == [2, 2]
    assert [float(row["expanded_atoms_per_geometric_A3"]) for row in rows] == [2, 2]
    assert [float(row["geometric_atoms_per_A3"]) for row in rows] == [1, 1]
    assert [int(row["atoms"]) for row in rows] == ([2, 2] if expand else [1, 1])
    assert [row["density_atoms_per_A3"] for row in rows] == (["", ""] if expand else ["1.0", "1.0"])
    assert all(list(json.loads(row["neighbor_expanded_jaccard"]).values()) == [1.0] for row in rows)
    assert all(json.loads(row["global_expanded_atom_multiplicity_histogram"]) == {"2": 2} for row in rows)
    assert len({row["selection_scope"] for row in rows}) == 1


@pytest.mark.parametrize("module", ENTRY_POINTS)
def test_zero_volume_cli_csv_blanks_volume_normalized_descriptors(monkeypatch, tmp_path, module):
    rows = export_grid_csv(
        monkeypatch, module, [atom(1, (0, 0, 0))], tmp_path / "zero.csv",
        expand=False, physical=True,
    )
    assert [int(row["i"]) for row in rows] == [0, 1]
    assert [int(row["geometric_atoms"]) for row in rows] == [0, 1]
    for row in rows:
        assert float(row["volume_A3"]) == 0
        assert all(axis in row["degenerate_axes"] for axis in "xyz")
        assert row["density_atoms_per_A3"] == ""
        assert row["geometric_atoms_per_A3"] == ""
        assert row["expanded_atoms_per_geometric_A3"] == ""
        assert row["vdw_occupancy_fraction"] == ""


@pytest.mark.parametrize("module", ENTRY_POINTS)
def test_grid_cli_rejects_empty_atom_dataset(monkeypatch, capsys, module):
    calls = []

    def next_input(prompt):
        calls.append(prompt)
        assert len(calls) <= 2
        return "N"

    monkeypatch.setattr(module, "_safe_input", next_input)
    monkeypatch.setattr(module, "pymol_available", False)
    module.subdividir_estrutura_em_grids([], "synthetic")
    message = capsys.readouterr().out.lower()
    assert any(word in message for word in ("empty", "no atoms", "no selected atoms", "vazi", "nenhum"))


def test_bulk_production_partition_matches_oracle_when_subdivision_faces_round_together():
    low, high = 1.0, math.nextafter(1.0, math.inf)
    shape = (8, 3, 1)
    limits = bounds(x=(low, high), y=(0, 0), z=(0, 1))
    coordinates = [low, Fraction(low) + (Fraction(high) - Fraction(low)) / 8, high]
    grid = make_grid(limits, *shape)
    items = [SimpleNamespace(x=x, y=0, z=0.5, id=i) for i, x in enumerate(coordinates)]
    memberships = partition_atoms(items, grid)
    assert len(memberships) == 24
    assert all(cell.degenerate_axes == ("y",) and cell.volume == 0 for cell in grid)
    assert [[a.id for a in memberships[index]] for index in [(0, 2, 0), (1, 2, 0), (7, 2, 0)]] == [
        [0], [1], [2]
    ]
    reference = partition([Atom(item.id, 0, (item.x, item.y, item.z)) for item in items],
                          tuple(limits.values()), shape)
    assert {cell: [a.id for a in members] for cell, members in memberships.items()} == {
        cell: [a.atom_id for a in members] for cell, members in reference.items()
    }


def test_bulk_selection_diagnostics_preserve_occurrence_and_residue_information():
    selected = [
        atom(1, (-0.8, 0, 0)),
        atom(2, (0.2, 0, 0)),
        atom(3, (0.45, 0, 0), chain="B"),
    ]
    grid = make_grid(bounds(), 2, 1, 1)
    memberships = partition_atoms(selected, grid)
    summary = summarize_selections(selected, memberships)
    assert summary.atom_multiplicity == (2, 2, 1)
    assert sorted(summary.residue_multiplicity.values()) == [1, 2]
    assert summary.expansion_factor == 5 / 3
    assert list(summary.residue_counts.values()) == [1, 2]
    assert list(summary.neighbor_jaccard.values()) == [2 / 3]
    assert list(summary.extent.values()) == [
        ((-0.8, 0.2), (0, 0), (0, 0)),
        ((-0.8, 0.45), (0, 0), (0, 0)),
    ]
    assert [len(group) for group in memberships.values()] == [1, 2]
    assert [len(group) for group in summary.expanded.values()] == [2, 3]


@pytest.mark.parametrize("bounds_x", [(1e-201, 2e-201), (1e200, 1e201)])
def test_unrepresentable_positive_volume_stays_distinct_from_degenerate_axis(bounds_x):
    grid = make_grid(bounds(x=bounds_x, y=bounds_x, z=bounds_x), 1, 1, 1)
    assert grid[0].degenerate_axes == ()
    assert grid[0].volume is None


def test_matching_atom_serials_remain_distinct_geometric_records():
    first = atom(41, (-0.5, 0.0, 0.0), modelo=0)
    second = atom(41, (0.5, 0.0, 0.0), modelo=1)
    memberships = partition_atoms([first, second], make_grid(bounds(), 2, 1, 1))
    assert list(memberships.values()) == [[first], [second]]
    assert first is not second


@pytest.mark.parametrize("module", ENTRY_POINTS)
def test_positive_volume_baseline_estimator_stays_in_production(module):
    cube = bounds((0, 0.75), (0, 0.75), (0, 0.75))
    occupancy = module._compute_physical_grid_stats(
        [atom(1, (0.375, 0.375, 0.375))], cube, 1, 1, 1, 0.5
    )[(0, 0, 0)]
    assert occupancy["vdw_volume_A3"] == 1.0
    assert occupancy["vdw_occupancy_fraction"] == pytest.approx(1.0 / 0.75**3)


@pytest.mark.parametrize("module", ENTRY_POINTS)
def test_legacy_compatibility_wrappers_retain_keyword_parameters(module):
    items = [atom(1, (-1, 0, 0)), atom(2, (1, 0, 0))]
    grid = module.calcular_grids(dimensoes=bounds(), nx=2, ny=1, nz=1)
    members, residue_identifiers = module.buscar_aminoacidos_no_grid(
        matriz_pdb=items, grid=grid[0], incluir_aminoacidos_completos=True
    )
    assert members == items
    assert residue_identifiers == [1]


def test_alpha_source_matches_the_audited_git_baseline():
    from pathlib import Path
    from benchmarks.task_01b_baseline import source

    root = Path(__file__).resolve().parents[1]
    assert (root / "qcore_alpha.py").read_bytes() == source("qcore_alpha")


@pytest.mark.parametrize("module", ENTRY_POINTS)
def test_additive_sampling_uses_a_separate_descriptor(module):
    cube = bounds((0, 0.75), (0, 0.75), (0, 0.75))
    atom_a = atom(1, (0.375, 0.375, 0.375))
    atom_b = atom(2, (0.375, 0.375, 0.375))
    stats = module._compute_physical_grid_stats(
        [atom_a, atom_b], cube, 1, 1, 1, 0.5, "sum"
    )[(0, 0, 0)]
    assert stats["vdw_volume_A3"] == 2
    assert stats["vdw_occupancy_fraction"] is None
    assert stats["vdw_additive_volume_to_cell_ratio"] == pytest.approx(2.0 / 0.75**3)
