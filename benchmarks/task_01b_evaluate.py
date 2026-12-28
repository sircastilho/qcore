"""Compare production grid membership with the TASK 01 oracle and baseline.

All statements about source compatibility are based on the selected atom universe
and do not certify the baseline residue key across structural models.
"""
from collections import Counter
from dataclasses import dataclass
from contextlib import redirect_stdout
from hashlib import sha256
from importlib import import_module, metadata
from io import StringIO
import json
import platform
from random import Random
from statistics import median
import time
import tracemalloc

from .task_01_reference import Atom, expand, overlap, partition
from .task_01_evaluate import cases, _serial
from .task_01b_baseline import BASELINE, ROOT, load

SEED = 812304
WORKLOADS = ((240, 4), (960, 8), (2400, 12))
DIMENSIONS = {axis: (0.0, 1.0) for axis in "xyz"}
REPEATS = 3


@dataclass(frozen=True)
class GeometryAtom:
    id: int
    x: float
    y: float
    z: float
    residuo: str
    cadeia: str
    sequencia: int
    icode: str


def measure(run):
    """Separate wall-clock timing from one peak Python allocation measurement."""
    elapsed = []
    for _ in range(REPEATS):
        start = time.perf_counter()
        run()
        elapsed.append(time.perf_counter() - start)
    tracemalloc.start()
    try:
        run()
        _, peak = tracemalloc.get_traced_memory()
    finally:
        tracemalloc.stop()
    return {"median_seconds": median(elapsed), "samples_seconds": elapsed,
            "tracemalloc_peak_bytes": peak}


def identifiers(cells, key):
    return {index: tuple(map(key, values)) for index, values in cells.items()}


def associations(cells):
    return sum(map(len, cells.values()))


def scan(module, atoms, grids, expanded=False):
    return {(cell.i, cell.j, cell.k): module.buscar_aminoacidos_no_grid(atoms, cell, expanded)[0]
            for cell in grids}


def baseline_expand(atoms, geometric):
    return {index: _legacy_expand_cell(atoms, members) for index, members in geometric.items()}


def _legacy_expand_cell(atoms, members):
    def key(atom):
        return atom.residuo, atom.cadeia, atom.sequencia, atom.icode

    if not members:
        return []
    keys = {key(atom) for atom in members}
    return [atom for atom in atoms if key(atom) in keys]


def benchmark(spatial, legacy):
    """Compare equivalent memberships and measure geometry and expansion separately."""
    rows = []
    for n_atoms, n in WORKLOADS:
        generator = Random(SEED + n_atoms)
        # A dyadic grid and deterministic three-atom residues ensure a precisely
        # reproducible input. Leave an explicit margin around all ideal faces.
        coordinates = []
        while len(coordinates) < n_atoms:
            point = tuple(generator.randrange(1, 2**21) / 2**21 for _ in "xyz")
            if all(abs(n * coordinate - round(n * coordinate)) > 1e-6 for coordinate in point):
                coordinates.append(point)
        atoms = [GeometryAtom(i, *point, "GLY", "A", i // 3, "")
                 for i, point in enumerate(coordinates)]
        reference = [Atom(atom.id, atom.sequencia, point)
                     for atom, point in zip(atoms, coordinates, strict=True)]
        shape = (n,) * 3

        def baseline_geometry():
            return scan(legacy, atoms, legacy.calcular_grids(DIMENSIONS, *shape))

        def production_geometry():
            return spatial.partition_atoms(atoms, spatial.make_grid(DIMENSIONS, *shape))

        def reference_geometry():
            return partition(reference, tuple(DIMENSIONS.values()), shape)

        base_cells, prod_cells, ref_cells = (run() for run in
                                              (baseline_geometry, production_geometry,
                                               reference_geometry))
        geometry = identifiers(ref_cells, lambda atom: atom.atom_id)
        assert geometry == identifiers(base_cells, lambda atom: atom.id)
        assert geometry == identifiers(prod_cells, lambda atom: atom.id)

        def baseline_expansion():
            return baseline_expand(atoms, base_cells)

        def production_expansion():
            return spatial.expand_memberships(atoms, prod_cells)

        def reference_expansion():
            return expand(reference, ref_cells)

        base_exp, prod_exp, ref_exp = (run() for run in
                                        (baseline_expansion, production_expansion,
                                         reference_expansion))
        expanded = {index: set(ids) for index, ids in
                    identifiers(ref_exp, lambda atom: atom.atom_id).items()}
        assert expanded == {index: set(ids) for index, ids in
                            identifiers(base_exp, lambda atom: atom.id).items()}
        assert expanded == {index: set(ids) for index, ids in
                            identifiers(prod_exp, lambda atom: atom.id).items()}
        rows.append({
            "atoms": n_atoms, "requested_shape": shape, "cells": n**3,
            "geometric_associations": associations(ref_cells),
            "expanded_associations": associations(ref_exp),
            "per_atom_geometry_matches": True, "per_cell_expansion_matches": True,
            "geometry": {name: measure(run) for name, run in (
                ("baseline", baseline_geometry), ("production", production_geometry),
                ("rational_reference", reference_geometry))},
            "expansion_given_memberships": {name: measure(run) for name, run in (
                ("baseline", baseline_expansion), ("production", production_expansion),
                ("rational_reference", reference_expansion))},
        })
    return rows


def production_case(case, module, spatial):
    dimensions = dict(zip("xyz", case.bounds, strict=True))
    atoms = [module.Atomo(_serial(atom, i), "C", atom.residue_id.name,
                           atom.residue_id.chain, atom.residue_id.sequence, *atom.xyz,
                           0, "ATOM", icode=atom.residue_id.insertion,
                           modelo=atom.residue_id.model, hetflag=atom.residue_id.hetero,
                           altloc="A" if atom.atom_id == "inside:altA" else "")
             for i, atom in enumerate(case.atoms)]
    id_map = {id(adapted): atom.atom_id for adapted, atom in zip(atoms, case.atoms, strict=True)}
    identity = lambda atom: id_map[id(atom)]
    try:
        grid = module.calcular_grids(dimensions, *case.shape)
        geometric = spatial.partition_atoms(atoms, grid)
        expanded = spatial.expand_memberships(atoms, geometric)
    except (ValueError, TypeError, OverflowError) as error:
        if not case.invalid:
            raise
        return {"rejected": True, "message": str(error), "exception": type(error).__name__}
    assert not case.invalid, case.name
    counts = Counter(identity(atom) for cell in geometric.values() for atom in cell)
    assert counts == Counter(id_map.values())
    expected = partition(case.atoms, case.bounds, case.shape)
    assert identifiers(geometric, identity) == identifiers(expected, lambda atom: atom.atom_id)
    for index, cell in expanded.items():
        keys = {(a.residuo, a.cadeia, a.sequencia, a.icode) for a in geometric[index]}
        target = tuple(identity(a) for a in atoms if (a.residuo, a.cadeia, a.sequencia, a.icode) in keys)
        assert set(identifiers({index: cell}, identity)[index]) == set(target)
    by_identity = overlap(expected, expand(case.atoms, expected))
    summary = spatial.summarize_selections(atoms, geometric)
    assert expanded == summary.expanded
    return {
        "cells": len(grid),
        "rejected": False,
        "exclusive_associations": associations(geometric),
        "expanded_associations": associations(expanded),
        "matches_rational_geometry": True,
        "matches_full_identity_expansion": all(
            set(actual) == set(wanted) for actual, wanted in zip(
                identifiers(expanded, identity).values(),
                identifiers(expand(case.atoms, expected), lambda atom: atom.atom_id).values(),
                strict=True)),
        "full_identity_expansion_factor": by_identity["expansion_factor"],
        "production_expansion_factor": summary.expansion_factor,
        "production_atom_multiplicity": list(zip(id_map.values(), summary.atom_multiplicity, strict=True)),
        "production_residue_key_multiplicity": list(summary.residue_multiplicity.items()),
        "production_unique_residue_keys": list(summary.residue_counts.items()),
        "production_expanded_extent": list(summary.extent.items()),
        "production_neighbor_jaccard": [[a, b, value] for (a, b), value in summary.neighbor_jaccard.items()],
        "degenerate_axes": list(grid[0].degenerate_axes),
        "geometric_cell_volume": grid[0].volume,
        "geometric_memberships": list(identifiers(geometric, identity).items()),
        "expanded_memberships": list(identifiers(expanded, identity).items()),
    }


def evaluate(benchmark_enabled=True):
    with redirect_stdout(StringIO()):
        primary = import_module("qcore")
        studio = import_module("qcore_studio")
        spatial = import_module("qcore_spatial")
        legacy = load("qcore")
    evaluated = {}
    for case in cases():
        row = production_case(case, primary, spatial)
        studio_row = production_case(case, studio, spatial)
        assert row == studio_row, case.name
        evaluated[case.name] = {"design": case.purpose, **row, "primary_studio_agree": True}
    return {
        "baseline": BASELINE,
        "source_sha256": {name: sha256((ROOT / name).read_bytes()).hexdigest()
                          for name in ("qcore.py", "qcore_studio.py", "qcore_spatial.py")},
        "platform": platform.platform(), "python": platform.python_version(),
        "versions": {name: metadata.version(name) for name in ("numpy", "biopython", "pandas", "pytest")},
        "fixture_source": "benchmarks/synthetic/task_01_cases.json", "benchmark_seed": SEED,
        "analysis": "Python traced allocation peak excludes native library buffers; timing excludes tracemalloc.",
        "benchmark_repeats": REPEATS,
        "cases": evaluated, "performance": benchmark(spatial, legacy) if benchmark_enabled else [],
    }


if __name__ == "__main__":
    out = ROOT / "results/task_01b_production.json"
    out.write_text(json.dumps(evaluate(), indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(out.relative_to(ROOT))
