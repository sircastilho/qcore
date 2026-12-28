"""Shared exclusive geometry and selected-residue operations for Q-CoRe."""
from __future__ import annotations

from bisect import bisect_right
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from fractions import Fraction
from itertools import product
import math
from numbers import Integral

from qcore_identity import residue_key

AXES = ("x", "y", "z")


def _exact(value):
    if isinstance(value, (str, bytes, bool)):
        raise ValueError(f"Expected a finite real coordinate, received {value!r}.")
    try:
        if hasattr(value, "as_integer_ratio"):
            return Fraction(*value.as_integer_ratio())
        return Fraction(value)
    except (TypeError, ValueError, OverflowError) as error:
        raise ValueError(f"Expected a finite real coordinate, received {value!r}.") from error


def _binary64(value):
    try:
        return float(value)
    except OverflowError as error:
        raise ValueError("Axis bounds must lie in the finite binary64 range.") from error


def _round_up(value):
    nearest = _binary64(value)
    return math.nextafter(nearest, math.inf) if nearest < value else nearest


@dataclass(frozen=True)
class _Axis:
    name: str
    exact_edges: tuple
    display_edges: tuple
    ownership_edges: tuple
    minimum_float: float
    maximum_float: float

    @classmethod
    def build(cls, name, bounds, count):
        lower, upper = map(_exact, bounds)
        if lower > upper:
            raise ValueError(f"Axis {name} has a minimum greater than its maximum.")
        width = (upper - lower) / count
        exact_edges = tuple(lower + step * width for step in range(count + 1))
        display_edges = tuple(map(_binary64, exact_edges))
        # For binary64 p and rational e, p >= e iff p >= ceil_binary64(e).
        # Derive the thresholds once at grid construction. bisect keeps the
        # right-cell convention even when several thresholds round identically.
        minimum_float = _round_up(lower)
        maximum_float = -_round_up(-upper)
        ownership_edges = tuple(map(_round_up, exact_edges[1:-1]))
        return cls(name, exact_edges, display_edges, ownership_edges, minimum_float, maximum_float)

    @property
    def degenerate(self):
        return self.exact_edges[0] == self.exact_edges[-1]

    def index(self, value):
        if type(value) is float:
            if not math.isfinite(value):
                raise ValueError(f"Axis {self.name} coordinate must be finite: {value!r}.")
            if not self.minimum_float <= value <= self.maximum_float:
                raise ValueError(f"Axis {self.name} coordinate {value!r} is outside the grid bounds.")
            return bisect_right(self.ownership_edges, value)

        coordinate = _exact(value)
        if not self.exact_edges[0] <= coordinate <= self.exact_edges[-1]:
            raise ValueError(f"Axis {self.name} coordinate {value!r} is outside the grid bounds.")
        return bisect_right(self.exact_edges, coordinate, 1, len(self.exact_edges) - 1) - 1


def _represented_volume(widths):
    volume = math.prod(widths)
    if volume == 0:
        return 0.0
    try:
        represented = float(volume)
    except OverflowError:
        return None
    return represented if math.isfinite(represented) and represented > 0 else None


@dataclass(frozen=True)
class Grid:
    """One grid cell with display bounds and global ownership metadata."""

    i: int
    j: int
    k: int
    nxmin: float
    nxmax: float
    nymin: float
    nymax: float
    nzmin: float
    nzmax: float
    is_last_x: bool
    is_last_y: bool
    is_last_z: bool
    _axes: tuple = field(default=(), repr=False)
    _volume: float | None = field(default=None, repr=False)

    @property
    def index(self):
        return self.i, self.j, self.k

    @property
    def degenerate_axes(self):
        if self._axes:
            return tuple(axis.name for axis in self._axes if axis.degenerate)
        return tuple(name for name, (lower, upper) in zip(AXES, self.bounds) if lower == upper)

    @property
    def collapsed_display_axes(self):
        """Axes of positive width whose two displayed faces round to one value."""
        if not self._axes:
            return ()
        return tuple(
            axis.name for axis, (lower, upper) in zip(self._axes, self.bounds)
            if not axis.degenerate and lower == upper
        )

    @property
    def bounds(self):
        return ((self.nxmin, self.nxmax), (self.nymin, self.nymax), (self.nzmin, self.nzmax))

    @property
    def volume(self):
        """Geometric volume; None if positive and not representable as finite binary64."""
        if self._axes:
            return self._volume
        return _represented_volume(_exact(upper) - _exact(lower) for lower, upper in self.bounds)

    def contains(self, atom):
        if self._axes:
            return _atom_index(atom, self._axes) == self.index

        # Support direct construction of a standalone cell with represented faces.
        coordinates = (_exact(atom.x), _exact(atom.y), _exact(atom.z))
        final = (self.is_last_x, self.is_last_y, self.is_last_z)
        return all(
            lower <= coordinate and (coordinate <= upper if last else coordinate < upper)
            for coordinate, (lower, upper), last in zip(coordinates, self.bounds, final)
        )


def make_grid(bounds, nx, ny, nz):
    """Create all legal cells in index order from explicit x, y and z bounds."""
    shape = nx, ny, nz
    if any(isinstance(n, bool) or not isinstance(n, Integral) or n < 1 for n in shape):
        raise ValueError("Subdivision counts must be positive integers.")
    try:
        pairs = tuple(tuple(bounds[name]) for name in AXES)
    except (KeyError, TypeError) as error:
        raise ValueError("Grid bounds must define one (minimum, maximum) pair for each of x, y and z.") from error
    if any(len(pair) != 2 for pair in pairs):
        raise ValueError("Grid bounds must define one (minimum, maximum) pair for each of x, y and z.")

    axes = tuple(_Axis.build(name, pair, int(n)) for name, pair, n in zip(AXES, pairs, shape))
    volume = _represented_volume(axis.exact_edges[1] - axis.exact_edges[0] for axis in axes)
    cells = []
    for index in product(*(range(n) for n in shape)):
        faces = [axis.display_edges[step] for axis, i in zip(axes, index) for step in (i, i + 1)]
        terminal = tuple(i == n - 1 for i, n in zip(index, shape))
        cells.append(Grid(*index, *faces, *terminal, axes, volume))
    return cells



def calcular_grids(dimensoes, nx, ny, nz):
    """Keep the established grid-builder signature for both entry points."""
    return make_grid(dimensoes, nx, ny, nz)

def validate_coordinates(atoms):
    """Check coordinate finiteness before deriving bounds from an atom universe."""
    for atom in atoms:
        for value in (atom.x, atom.y, atom.z):
            if type(value) is float:
                if not math.isfinite(value):
                    raise ValueError(f"Atom {atom.id!r} has a nonfinite coordinate: {value!r}.")
            else:
                _exact(value)


def _atom_index(atom, axes):
    return (axes[0].index(atom.x), axes[1].index(atom.y), axes[2].index(atom.z))


def partition_atoms(atoms, grids):
    """Return exclusive memberships, including every empty cell in the generated grid."""
    grids = list(grids)
    if not grids or not grids[0]._axes:
        raise ValueError("Exclusive assignment requires a grid built from explicit global bounds.")
    axes = grids[0]._axes
    memberships = {}
    for cell in grids:
        if cell._axes is not axes or cell.index in memberships:
            raise ValueError("Supply each cell from one generated grid exactly once.")
        memberships[cell.index] = []
    if len(memberships) != math.prod(len(axis.exact_edges) - 1 for axis in axes):
        raise ValueError("Exclusive assignment requires all cells of the generated grid.")

    for atom in atoms:
        memberships[_atom_index(atom, axes)].append(atom)
    return memberships


def _expand_cell(atoms, members):
    residue_keys = {residue_key(atom) for atom in members}
    return [atom for atom in atoms if residue_key(atom) in residue_keys]


def select_cell(atoms, cell, expand=False):
    """Compatibility entry point for the single-cell inquiry."""
    members = [atom for atom in atoms if cell.contains(atom)]
    if expand and members:
        members = _expand_cell(atoms, members)
    return members, sorted({atom.sequencia for atom in members})



def buscar_aminoacidos_no_grid(matriz_pdb, grid, incluir_aminoacidos_completos=False):
    """Keep the established single-cell selection signature."""
    return select_cell(matriz_pdb, grid, expand=incluir_aminoacidos_completos)

def expand_memberships(atoms, memberships):
    """Expand every cell by residue intersection within the selected atom universe."""
    by_residue = defaultdict(list)
    for index, atom in enumerate(atoms):
        by_residue[residue_key(atom)].append(index)
    expanded = {}
    for cell, members in memberships.items():
        residue_keys = {residue_key(atom) for atom in members}
        indices = sorted(index for key in residue_keys for index in by_residue[key])
        expanded[cell] = [atoms[index] for index in indices]
    return expanded


@dataclass(frozen=True)
class SelectionSummary:
    expanded: dict
    residue_counts: dict
    atom_multiplicity: tuple
    residue_multiplicity: dict
    expansion_factor: float | None
    extent: dict
    neighbor_jaccard: dict


def summarize_selections(atoms, memberships):
    """Count associations in expanded selections; empty/empty Jaccard is unavailable."""
    expanded = expand_memberships(atoms, memberships)
    atom_owners = Counter()
    residue_owners = Counter()
    residue_counts, extent, atom_sets = {}, {}, {}
    for index, members in expanded.items():
        identities = {id(atom) for atom in members}
        residues = {residue_key(atom) for atom in members}
        atom_owners.update(identities)
        residue_owners.update(residues)
        atom_sets[index] = identities
        residue_counts[index] = len(residues)
        coordinates = ((atom.x, atom.y, atom.z) for atom in members)
        extent[index] = tuple((min(values), max(values)) for values in zip(*coordinates)) if members else None

    neighbor_jaccard = {}
    for index, first in atom_sets.items():
        for axis in range(3):
            other = tuple(value + (axis == dimension) for dimension, value in enumerate(index))
            if other in atom_sets:
                second = atom_sets[other]
                union = first | second
                neighbor_jaccard[index, other] = len(first & second) / len(union) if union else None

    factor = sum(map(len, expanded.values())) / len(atoms) if atoms else None
    return SelectionSummary(
        expanded, residue_counts, tuple(atom_owners[id(atom)] for atom in atoms),
        dict(residue_owners), factor, extent, neighbor_jaccard,
    )
