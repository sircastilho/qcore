"""Selected-residue completeness and identity isolation."""

from collections import Counter

import pytest

import qcore
import qcore_alpha
import qcore_studio
from benchmarks.task_01_reference import Atom, expand, overlap, partition

from test_task01_baseline import atom, baseline_cells, bounds, owner_ids


@pytest.mark.parametrize("module", [qcore, qcore_studio, qcore_alpha])
def test_whole_residue_spans_cells_intentionally_without_duplicating_within_cell(module):
    atoms = [
        atom(1, (-0.5, 0.25, 0.25)),
        atom(2, (0.5, 0.25, 0.25)),
        atom(3, (-0.25, 0.25, 0.25), chain="B"),
    ]
    geometric = baseline_cells(module, atoms, bounds(), (2, 1, 1))
    expanded = baseline_cells(module, atoms, bounds(), (2, 1, 1), expanded=True)
    assert [[item.id for item in group] for group in geometric.values()] == [[1, 3], [2]]
    assert [[item.id for item in group] for group in expanded.values()] == [[1, 2, 3], [1, 2]]
    assert Counter(item.id for group in expanded.values() for item in group) == {1: 2, 2: 2, 3: 1}
    assert all(len(group) == len(set(group)) for group in expanded.values())
    assert set().union(*map(set, expanded.values())) == set(atoms)


@pytest.mark.parametrize("module", [qcore, qcore_studio])
def test_insertion_codes_remain_distinct_in_modern_expansion(module):
    first = atom(1, (-0.5, 0.25, 0.25), icode="A")
    second = atom(2, (0.5, 0.25, 0.25), icode="B")
    expanded = baseline_cells(module, [first, second], bounds(), (2, 1, 1), expanded=True)
    assert owner_ids(expanded, first) == ((0, 0, 0),)
    assert owner_ids(expanded, second) == ((1, 0, 0),)


@pytest.mark.xfail(strict=True, reason="Alpha expansion key omits insertion code")
def test_alpha_should_preserve_insertion_codes():
    first = atom(1, (-0.5, 0.25, 0.25), icode="A")
    second = atom(2, (0.5, 0.25, 0.25), icode="B")
    expanded = baseline_cells(qcore_alpha, [first, second], bounds(), (2, 1, 1), expanded=True)
    assert owner_ids(expanded, second) == ((1, 0, 0),)


@pytest.mark.parametrize("module", [qcore, qcore_studio])
@pytest.mark.parametrize("identity", [{"modelo": 1}, {"hetflag": "H_GLY"}], ids=["model", "hetero"])
def test_modern_should_preserve_distinct_selected_residue_keys(module, identity):
    first = atom(1, (-0.5, 0.25, 0.25))
    second = atom(1, (0.5, 0.25, 0.25), **identity)
    expanded = baseline_cells(module, [first, second], bounds(), (2, 1, 1), expanded=True)
    assert owner_ids(expanded, first) == ((0, 0, 0),)
    assert owner_ids(expanded, second) == ((1, 0, 0),)


def test_reference_expansion_matches_independent_residue_incidence():
    residue_a = (0, "A", " ", 1, "A")
    residue_b = (0, "A", " ", 1, "B")
    residue_c = (1, "A", " ", 1, "A")
    residue_d = (0, "B", " ", 1, "A")
    atoms = tuple(
        Atom((model, chain, serial, altloc), residue, (x, 0, 0))
        for residue, serial, altloc, x in [
            (residue_a, 1, "B", 0),
            (residue_a, 2, "", 1),
            (residue_a, 3, "", 3),
            (residue_b, 4, "", 0),
            (residue_c, 1, "B", 3),
            (residue_d, 1, "B", 0),
        ]
        for model, chain, *_ in [residue]
    )
    cells = partition(atoms, ((0, 4), (0, 1), (0, 1)), (4, 1, 1))
    expanded = expand(atoms, cells)
    known_indices = {
        (0, 0, 0): {0, 1, 2, 3, 5},
        (1, 0, 0): {0, 1, 2},
        (2, 0, 0): set(),
        (3, 0, 0): {0, 1, 2, 4},
    }
    for index, known in known_indices.items():
        assert set(expanded[index]) == {atoms[i] for i in known}
        assert len(expanded[index]) == len(known)
        assert set(cells[index]) <= set(expanded[index])
    assert set().union(*map(set, expanded.values())) == set(atoms)
    multiplicity = Counter(member.atom_id for group in expanded.values() for member in group)
    assert [multiplicity[member.atom_id] for member in atoms] == [3, 3, 3, 1, 1, 1]
    assert sum(multiplicity.values()) / len(atoms) == 2
    assert overlap(cells, expanded) == {
        "atom_multiplicity": dict(multiplicity),
        "residue_multiplicity": {residue_a: 3, residue_b: 1, residue_c: 1, residue_d: 1},
        "expansion_factor": 2,
        "adjacent_jaccard": {
            ((0, 0, 0), (1, 0, 0)): 3 / 5,
            ((1, 0, 0), (2, 0, 0)): 0,
            ((2, 0, 0), (3, 0, 0)): 0,
        },
    }


def test_pdb_selected_altloc_stays_within_flattened_residue_universe():
    pdb = """ATOM      1  N   GLY A   1      -1.000   0.000   0.000  1.00 20.00           N
ATOM      2  CA AGLY A   1      -0.500   0.000   0.000  0.25 20.00           C
ATOM      3  CA BGLY A   1       0.500   0.000   0.000  0.75 20.00           C
END
"""
    structure = qcore.ler_estrutura_pdb(pdb, "pdb", "TASK01_ALTERNATE")
    assert structure is not None
    atoms = qcore.converter_estrutura_para_atomos(structure)
    assert [(item.id, item.altloc) for item in atoms] == [(1, ""), (3, "B")]
    expanded = baseline_cells(qcore, atoms, bounds(), (2, 1, 1), expanded=True)
    assert tuple([item.id for item in group] for group in expanded.values()) == ([1, 3], [1, 3])
