"""Synthetic fixtures and reproducible comparisons with the TASK 01 reference."""

from collections import Counter
from dataclasses import asdict, dataclass
from hashlib import sha256
from itertools import product
import json
import math
from pathlib import Path
import platform
import random
import warnings

import Bio
import numpy as np

from .task_01_reference import Atom, expand, overlap, partition
from .task_01b_baseline import BASELINE, load, source

ROOT = Path(__file__).resolve().parents[1]
SEED = 43101
UNIT_BOUNDS = ((0, 2), (0, 2), (0, 2))


@dataclass(frozen=True)
class Residue:
    model: int
    chain: str
    hetero: str
    sequence: int
    insertion: str = ""
    name: str = "GLY"


@dataclass(frozen=True)
class Case:
    name: str
    bounds: tuple
    shape: tuple
    atoms: tuple
    purpose: str
    invalid: bool = False


def cases():
    """Build fixed analytic cases and a seeded dyadic randomized fixture."""
    def fixture(name, points, bounds, shape, purpose, invalid=False):
        atoms = tuple(Atom(i, Residue(0, "A", " ", i), point)
                      for i, point in enumerate(points, start=1))
        return Case(name, bounds, shape, atoms, purpose, invalid)

    triples = tuple(product((0, 1, 2), repeat=3))
    rng = random.Random(SEED)
    random_points = tuple(tuple(rng.randint(-64, 64) / 16 for _ in range(3))
                          for _ in range(100))
    boundary_points = ((-1, 0, 0), (-2e-9, 0, 0), (-1e-9, 0, 0),
                       (math.nextafter(0.0, -math.inf), 0, 0),
                       (0, 0, 0), (math.nextafter(0.0, math.inf), 0, 0), (1, 0, 0))
    line_bounds = ((-1, 1), (0, 0), (0, 0))
    exact_translate = 2**20
    dyadic_offset = -9 * 2.0**-33
    dyadic_points = ((-1, 0, 0), (dyadic_offset, 0, 0), (1, 0, 0))
    crossing = Residue(0, "A", " ", 1)
    same_sequence_other_chain = Residue(0, "B", " ", 1)
    insertion = Residue(0, "A", " ", 1, "A")
    other_model = Residue(1, "A", " ", 1)
    hetero = Residue(0, "A", "H_GLY", 1)
    single_cell = Residue(0, "A", " ", 5)
    two_cells = Residue(0, "A", " ", 6)
    residue_case = Case("residue_identity", ((0, 3), (0, 1), (0, 1)), (3, 1, 1), (
        Atom("cross:m0:1", crossing, (0.2, 0, 0)),
        Atom("cross:m0:2", crossing, (1, 0, 0)),
        Atom("cross:m0:3", crossing, (2.6, 0, 0)),
        Atom("chainB:1", same_sequence_other_chain, (0.1, 0, 0)),
        Atom("chainB:2", same_sequence_other_chain, (0.7, 0, 0)),
        Atom("insertionA:1", insertion, (2.9, 0, 0)),
        Atom("cross:m1:1", other_model, (2.2, 0, 0)),
        Atom("hetero:1", hetero, (2.4, 0, 0)),
        Atom("inside:1", single_cell, (1.1, 0, 0)),
        Atom("inside:altA", single_cell, (1.8, 0, 0)),
        Atom("two:1", two_cells, (0.4, 0, 0)),
        Atom("two:2", two_cells, (1.6, 0, 0)),
    ), "Three-cell and two-cell residues, exact boundary, inscode, chains, repeated "
       "atom serial across models, hetero identity and selected alternate A. Alternate B "
       "is outside the selected universe and has no fixture atom.")

    chemistry = Case("clean_residue_overlap", UNIT_BOUNDS, (2, 1, 1), (
        Atom("span:left", crossing, (0.25, 0, 0)),
        Atom("span:right", crossing, (1.25, 0, 0)),
        Atom("inside:1", single_cell, (0.5, 0, 0)),
        Atom("inside:2", single_cell, (0.75, 0, 0)),
        Atom("right:only", two_cells, (1.75, 0, 0)),
    ), "Isolated analytic overlap: geometric counts (3, 2), expanded counts (4, 3), "
       "two shared identities and five union identities.")

    near_face_residue = Case("boundary_expands_residue", ((0, 2), (0, 1), (0, 1)), (2, 1, 1), (
        Atom("seed:left", crossing, (0.25, 0, 0)),
        Atom("seed:near_face", crossing, (math.nextafter(1.0, -math.inf), 0, 0)),
        Atom("seed:right_control", two_cells, (1.5, 0, 0)),
    ), "One reassigned atom adds its entire two-atom residue to the right cell.")

    return (
        fixture("single_atom", ((0, 0, 0),), ((0, 0),) * 3, (2, 3, 4), "Isolated atom, three zero spans."),
        fixture("two_atoms", ((-2, 0, 0), (2, 0, 0)), ((-2, 2), (0, 0), (0, 0)), (5, 2, 1),
                "Linear structure, empty cells, global minimum and maximum."),
        fixture("cubic_lattice", triples, UNIT_BOUNDS, (2, 2, 2), "All axes include internal planes, edges and corners."),
        fixture("rectangular_lattice", tuple(product((-4, -2, 0), (0, 1, 2, 3), (-3, 0))),
                ((-4, 0), (0, 3), (-3, 0)), (5, 5, 1), "Negative coordinates and requested 25 cells."),
        fixture("planar", tuple(product((0, 1, 2), (0, 1, 2), (0,))), ((0, 2), (0, 2), (0, 0)),
                (2, 2, 3), "Planar structure with a subdivided zero-span z axis."),
        fixture("boundary_nextafter", boundary_points, line_bounds, (2, 1, 1),
                "Exact and adjacent binary64 values at the interior face."),
        fixture("translated_boundary", tuple((x + 2**22, y, z) for x, y, z in boundary_points),
                ((2**22 - 1, 2**22 + 1), (0, 0), (0, 0)), (2, 1, 1),
                "Translation of near-boundary points; rounding can collapse offsets."),
        fixture("translation_exact_origin", dyadic_points, line_bounds, (2, 1, 1),
                "All coordinates remain exact after translation; near-face atom is left of the original shifted boundary."),
        fixture("translation_exact_displaced", tuple((x + exact_translate, y, z) for x, y, z in dyadic_points),
                ((exact_translate - 1, exact_translate + 1), (0, 0), (0, 0)), (2, 1, 1),
                "Translation by 2**20 preserves local offsets exactly but rounds the modern shifted boundary."),
        fixture("scaled_unit", ((0, 0, 0), (0.25, 0, 0), (1, 0, 0)), ((0, 1), (0, 0), (0, 0)),
                (2, 1, 1), "Unit-scale parent for uniform scaling."),
        fixture("scaled_tiny", ((0, 0, 0), (2.5e-13, 0, 0), (1e-12, 0, 0)),
                ((0, 1e-12), (0, 0), (0, 0)), (2, 1, 1), "Uniform scaling narrows cells below the modern fixed tolerance."),
        fixture("large_span", ((-1e308, 0, 0), (0, 0, 0), (1e308, 0, 0)),
                ((-1e308, 1e308), (0, 0), (0, 0)), (2, 1, 1),
                "Finite global range whose binary64 subtraction overflows."),
        fixture("empty", (), UNIT_BOUNDS, (3, 2, 1), "All geometric cells remain present."),
        fixture("random_dyadic", random_points, ((-4, 4),) * 3, (4, 4, 4),
                f"Uniform dyadic-coordinate draw, Python Random seed {SEED}."),
        fixture("outside", ((math.nextafter(1.0, math.inf), 0, 0),), line_bounds, (2, 1, 1),
                "Reject a coordinate outside the global maximum before indexing.", True),
        fixture("nonfinite", ((float("nan"), 0, 0), (float("inf"), 0, 0)), line_bounds, (2, 1, 1),
                "Reject nonfinite coordinates.", True),
        fixture("invalid_count_zero", ((0, 0, 0),), line_bounds, (0, 1, 1), "Reject zero subdivisions.", True),
        fixture("invalid_count_negative", ((0, 0, 0),), line_bounds, (-1, 1, 1), "Reject negative subdivisions.", True),
        fixture("invalid_count_float", ((0, 0, 0),), line_bounds, (2.0, 1, 1), "Reject float subdivisions.", True),
        chemistry, residue_case, near_face_residue,
    )


def _serial(atom, offset):
    if atom.atom_id in ("cross:m0:1", "cross:m1:1"):
        return 1
    return offset + 2


def baseline(case, module_name, whole_residue=False):
    """Exercise the production grid and selection functions without GUI or parsing."""
    module = load(module_name)
    dimensions = dict(zip("xyz", case.bounds, strict=True))
    atoms = []
    for offset, atom in enumerate(case.atoms):
        residue = atom.residue_id
        metadata = {}
        if module_name != "qcore_alpha":
            metadata = {"icode": residue.insertion, "modelo": residue.model, "hetflag": residue.hetero,
                        "altloc": "A" if atom.atom_id == "inside:altA" else ""}
        atoms.append(module.Atomo(_serial(atom, offset), "C", residue.name, residue.chain, residue.sequence,
                                 *atom.xyz, 0, "ATOM", **metadata))
    original_ids = {id(adapted): atom.atom_id for adapted, atom in zip(atoms, case.atoms, strict=True)}
    return {
        (cell.i, cell.j, cell.k): tuple(original_ids[id(atom)] for atom in
            module.buscar_aminoacidos_no_grid(atoms, cell, whole_residue)[0])
        for cell in module.calcular_grids(dimensions, *case.shape)
    }


def _counts(cells, atoms):
    all_ids = {atom.atom_id for atom in atoms}
    multiplicities = Counter(identity for members in cells.values() for identity in members)
    return {
        "cell_count": len(cells),
        "occupied_cells": sum(bool(members) for members in cells.values()),
        "total_associations": sum(multiplicities.values()),
        "missing_atoms": sorted(all_ids - multiplicities.keys(), key=str),
        "repeated_atoms": [[identity, n] for identity, n in multiplicities.items() if n > 1],
        "cell_members": [[index, members] for index, members in cells.items()],
    }


def _check_expansion(atoms, geometric, expanded):
    catalog = {atom.atom_id: atom.residue_id for atom in atoms}
    failures = []
    for index, members in expanded.items():
        geometric_residues = {catalog[identity] for identity in geometric[index]}
        expected = {identity for identity, residue in catalog.items() if residue in geometric_residues}
        actual = set(members)
        extra = sorted(actual - expected, key=str)
        missing = sorted(expected - actual, key=str)
        if extra or missing or len(members) != len(actual):
            failures.append({"index": index, "unexpected_atoms": extra, "missing_atoms": missing,
                             "within_cell_duplicates": len(members) - len(actual)})
    return {
        "matches_full_identity_expansion_of_own_geometric_cells": not failures,
        "mismatched_cells": failures,
    }


def _capture_baseline(case, module_name):
    record = {}
    memberships = {}
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        for occupancy in ("exclusive", "expanded"):
            try:
                cells = baseline(case, module_name, occupancy == "expanded")
                memberships[occupancy] = cells
                record[occupancy] = _counts(cells, case.atoms)
            except (ValueError, OverflowError, ZeroDivisionError, TypeError) as error:
                record[occupancy] = {"error": f"{type(error).__name__}: {error}"}
    if len(memberships) == 2:
        record["expansion_check"] = _check_expansion(case.atoms, memberships["exclusive"], memberships["expanded"])
    record["warnings"] = sorted({str(warning.message) for warning in caught})
    return record


def _reference(case):
    try:
        cells = partition(case.atoms, case.bounds, case.shape)
    except ValueError as error:
        return {"error": str(error)}
    direct = partition(case.atoms, case.bounds, case.shape, method="arithmetic")
    selected = expand(case.atoms, cells)
    redundancy = overlap(cells, selected)
    return {
        "exact_methods_agree": cells == direct,
        "exclusive": _counts({index: tuple(atom.atom_id for atom in members)
                              for index, members in cells.items()}, case.atoms),
        "expanded": _counts({index: tuple(atom.atom_id for atom in members)
                             for index, members in selected.items()}, case.atoms),
        "overlap": {
            "atom_multiplicity": list(redundancy["atom_multiplicity"].items()),
            "residue_multiplicity": [[asdict(residue), n] for residue, n in
                                      redundancy["residue_multiplicity"].items()],
            "expansion_factor": redundancy["expansion_factor"],
            "adjacent_jaccard": [[pair, jaccard] for pair, jaccard in redundancy["adjacent_jaccard"].items()],
        },
    }


def _floating_diagnostics():
    # Fraction arithmetic preserves the negative subnormal on either side of zero.
    tiny_left = math.nextafter(0.0, -math.inf)
    arithmetic_index = math.floor((tiny_left + 1.0) / 1.0)
    snapshots = []
    for center in (0.0, 2**22, 2**27):
        lower = math.nextafter(center, -math.inf)
        upper = math.nextafter(center, math.inf)
        current_edge = center - 1e-9
        snapshots.append({
            "boundary": center, "left_neighbor": lower, "right_neighbor": upper,
            "ulp_left": center - lower, "ulp_right": upper - center,
            "modern_shifted_boundary": current_edge, "represented_shift": center - current_edge,
        })
    return {
        "naive_arithmetic_example": {
            "bounds": [-1, 1], "count": 2, "x": tiny_left,
            "exact_edge_cell": 0, "binary64_arithmetic_cell": arithmetic_index,
            "explanation": "In binary64 x + 1 rounds to 1 before floor.",
        },
        "ulp_examples": snapshots,
        "illustrative_boundary_policies": [{
            "scenario": name, "domain": [a, b], "probe": x, "stored_edge": edge,
            "strict_shared_edge_cell": int(x >= edge),
            "absolute_shift_cell": int(x >= edge - 1e-9),
            "illustrative_width_relative_shift_cell": int(x >= edge - 1e-9 * ((b - a) / 2)),
            "illustrative_one_ulp_left_snap_cell": int(x >= math.nextafter(edge, -math.inf)),
        } for name, a, b, edge, x in (
            ("adjacent_predecessor", -1.0, 1.0, 0.0, tiny_left),
            ("epsilon_band", -1.0, 1.0, 0.0, -5e-10),
            ("tiny_span", 0.0, 1e-12, 5e-13, 2.5e-13),
        )],
        "degenerate": {
            case.name: {policy: _policy_result(case, policy) for policy in ("reject", "collapse", "preserve")}
            for case in cases() if case.name in {"single_atom", "two_atoms", "planar"}
        },
    }


def _policy_result(case, policy):
    try:
        cells = partition(case.atoms, case.bounds, case.shape, degenerate=policy)
    except ValueError as error:
        return {"error": str(error)}
    return _counts({index: tuple(atom.atom_id for atom in members)
                    for index, members in cells.items()}, case.atoms)


def evaluate():
    return {
        "baseline": BASELINE,
        "versions": {"python": platform.python_version(), "numpy": np.__version__, "biopython": Bio.__version__},
        "random_seed": SEED,
        "modern_absolute_tolerance_coordinate_units": 1e-9,
        "source_sha256": {f"{module}.py": sha256(source(module)).hexdigest()
                          for module in ("qcore", "qcore_studio", "qcore_alpha")},
        "cases": {case.name: {"description": case.purpose, "reference": _reference(case),
                             **{module: _capture_baseline(case, module)
                                for module in ("qcore", "qcore_studio", "qcore_alpha")}}
                  for case in cases()},
        "floating_diagnostics": _floating_diagnostics(),
    }


def _fixture_record():
    def encode_coordinate(value):
        return value if math.isfinite(value) else str(value)

    return {"seed": SEED, "coordinate_convention": "Synthetic in arbitrary coordinate units",
            "nonfinite_encoding": "nan or inf strings denote nonfinite test values",
            "cases": [{**asdict(case), "atoms": [{**asdict(atom),
                         "xyz": [encode_coordinate(value) for value in atom.xyz],
                         "baseline_serial": _serial(atom, i),
                         "selected_altloc": "A" if atom.atom_id == "inside:altA" else ""}
                       for i, atom in enumerate(case.atoms)]}
                      for case in cases()]}


def main():
    products = (
        (ROOT / "benchmarks/synthetic/task_01_cases.json", _fixture_record()),
        (ROOT / "results/task_01_validation.json", evaluate()),
    )
    for path, payload in products:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(payload, ensure_ascii=False, indent=2, allow_nan=False) + "\n",
                        encoding="utf-8")
        print(path.relative_to(ROOT))


if __name__ == "__main__":
    main()
