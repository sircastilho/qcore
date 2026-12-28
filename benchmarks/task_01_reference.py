"""Independent exact-arithmetic references for TASK 01 synthetic validation."""

from bisect import bisect_right
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from itertools import product
from numbers import Integral
from typing import Hashable


@dataclass(frozen=True)
class Atom:
    atom_id: Hashable
    residue_id: Hashable
    xyz: tuple


def _by_identity(atoms):
    catalog = {}
    for atom in atoms:
        if atom.atom_id in catalog:
            raise ValueError(f"Duplicate selected atom identity: {atom.atom_id!r}")
        catalog[atom.atom_id] = atom
    return catalog


def _fraction(value):
    """Preserve the exact rational value of the represented input."""
    try:
        return Fraction(value)
    except (ValueError, OverflowError, TypeError) as error:
        raise ValueError(f"Expected a finite real coordinate, received {value!r}") from error


def partition(atoms, bounds, shape, degenerate="preserve", method="edges"):
    """Return exclusive cell membership, including empty cells.

    Use half-open interior intervals and a closed global maximum.
    A preserved degenerate axis has every point in its last cell.
    Bounds and cell counts refer to three axes in x, y, z order.
    """
    if degenerate not in {"reject", "collapse", "preserve"}:
        raise ValueError(f"Unknown degenerate axis policy: {degenerate}")
    if method not in {"edges", "arithmetic"}:
        raise ValueError(f"Unknown assignment method: {method}")
    if len(bounds) != 3 or len(shape) != 3:
        raise ValueError("Three axis bounds and three subdivision counts are required.")
    if any(isinstance(n, bool) or not isinstance(n, Integral) or n < 1 for n in shape):
        raise ValueError("Subdivision counts must be positive integers.")

    axes = []
    for (lower, upper), requested_count in zip(bounds, shape, strict=True):
        lower, upper = _fraction(lower), _fraction(upper)
        count = int(requested_count)
        if lower > upper:
            raise ValueError("Axis bounds must be ordered.")
        if lower == upper:
            if degenerate == "reject" and count > 1:
                raise ValueError("A zero-span axis cannot be subdivided under this policy.")
            if degenerate == "collapse":
                count = 1
        width = (upper - lower) / count
        edges = None
        if method == "edges" and width:
            edges = tuple(lower + step * width for step in range(count + 1))
        axes.append((lower, upper, count, width, edges))

    values_by_id = _by_identity(atoms)
    cells = {index: [] for index in product(*(range(axis[2]) for axis in axes))}
    for atom in values_by_id.values():
        if len(atom.xyz) != 3:
            raise ValueError("An atom must have three coordinates.")
        index = []
        for raw, (lower, upper, count, width, edges) in zip(atom.xyz, axes, strict=True):
            coordinate = _fraction(raw)
            if not lower <= coordinate <= upper:
                raise ValueError(f"Atom {atom.atom_id!r} falls outside the supplied bounds.")
            if not width or coordinate == upper:
                index.append(count - 1)
            elif edges is not None:
                index.append(bisect_right(edges, coordinate) - 1)
            else:
                index.append((coordinate - lower) // width)
        cells[tuple(index)].append(atom)
    return {index: tuple(members) for index, members in cells.items()}


def expand(atoms, cells):
    """Restore the complete selected residue of each selected geometric atom."""
    catalog = _by_identity(atoms)
    expanded = {}
    for index, members in cells.items():
        residues = set()
        seen = set()
        for atom in members:
            if catalog.get(atom.atom_id) != atom or atom.atom_id in seen:
                raise ValueError(f"Invalid geometric atom at cell {index}: {atom.atom_id!r}")
            seen.add(atom.atom_id)
            residues.add(atom.residue_id)
        expanded[index] = tuple(atom for atom in catalog.values() if atom.residue_id in residues)
    return expanded


def overlap(geometric, expanded):
    """Summarize intentional overlap. Empty-pair Jaccard and empty F are undefined."""
    geometric_ids = {atom.atom_id for cell in geometric.values() for atom in cell}
    atom_counts = Counter()
    residue_counts = Counter()
    per_cell = {}
    for index, cell in expanded.items():
        per_cell[index] = {atom.atom_id for atom in cell}
        atom_counts.update(dict.fromkeys(atom.atom_id for atom in cell).keys())
        residue_counts.update(dict.fromkeys(atom.residue_id for atom in cell).keys())
    adjacent = {}
    for index, members in per_cell.items():
        for axis in range(3):
            neighbor = tuple(i + (axis == dimension) for dimension, i in enumerate(index))
            if neighbor in per_cell:
                other = per_cell[neighbor]
                union = members | other
                adjacent[index, neighbor] = len(members & other) / len(union) if union else None
    return {
        "atom_multiplicity": dict(atom_counts),
        "residue_multiplicity": dict(residue_counts),
        "expansion_factor": sum(atom_counts.values()) / len(geometric_ids) if geometric_ids else None,
        "adjacent_jaccard": adjacent,
    }
