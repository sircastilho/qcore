"""Reproduce TASK 01's local Git grid and descriptor observations."""
from __future__ import annotations

import ast
from collections import defaultdict
from fractions import Fraction
import json
import math
from pathlib import Path
import subprocess
from types import SimpleNamespace
import typing
from unittest.mock import patch

import numpy as np

from .task_01b_baseline import BASELINE, load

ROOT = Path(__file__).resolve().parents[1]
OUTPUT = ROOT / "results" / "task_01_history.json"
GRID_SYMBOLS = {"Grid", "calcular_grids", "buscar_aminoacidos_no_grid"}


def git(*arguments):
    return subprocess.check_output(["git", *arguments], cwd=ROOT, text=True)


def source_inventory():
    revisions = []
    blob_paths = defaultdict(set)
    for revision in git("rev-list", BASELINE).splitlines():
        sources = {}
        for entry in git("ls-tree", "-rz", revision).strip("\0").split("\0"):
            descriptor, path = entry.split("\t", 1)
            _, kind, object_id = descriptor.split()
            if kind == "blob" and path.endswith(".py"):
                sources[path] = object_id
                blob_paths[object_id].add(path)
        revisions.append({"revision": revision, "sources": sources})
    return revisions, blob_paths


def geometry_namespace(blob):
    tree = ast.parse(git("cat-file", "blob", blob), filename=blob)
    geometry = [node for node in tree.body if getattr(node, "name", None) in GRID_SYMBOLS]
    if {node.name for node in geometry} != GRID_SYMBOLS:
        raise ValueError(f"Incomplete geometry source in {blob}")
    subdivision, = [node for node in tree.body
                    if getattr(node, "name", None) == "subdividir_estrutura_em_grids"]
    label_expression, = [
        node.value for node in ast.walk(subdivision)
        if isinstance(node, ast.Assign)
        and any(isinstance(target, ast.Name) and target.id == "grid_name"
                for target in node.targets)
    ]
    namespace = {"np": np, "t": typing, "MatrizPDB": list}
    exec(compile(ast.Module(body=geometry, type_ignores=[]), blob, "exec"), namespace)
    label = compile(ast.Expression(label_expression), blob, "eval")
    return namespace["calcular_grids"], namespace["buscar_aminoacidos_no_grid"], label


def exercise_geometry(build_cells, select, label, subdivisions):
    bounds = {"x": (0.0, 5.0), "y": (0.0, 5.0), "z": (0.0, 1.0)}
    atoms = [
        SimpleNamespace(id=1, x=0., y=0., z=0., residuo="GLY", cadeia="A", sequencia=1, icode=""),
        SimpleNamespace(id=2, x=1., y=1., z=0.5, residuo="GLY", cadeia="A", sequencia=2, icode=""),
        SimpleNamespace(id=3, x=5., y=5., z=1., residuo="GLY", cadeia="A", sequencia=2, icode=""),
    ]
    grids = build_cells(bounds, *subdivisions)
    labels = [eval(label, {"__builtins__": {}}, {"g": cell}) for cell in grids]
    selections = {}
    for expand in (False, True):
        memberships = {str(atom.id): [] for atom in atoms}
        for cell, cell_label in zip(grids, labels, strict=True):
            selected, _ = select(atoms, cell, incluir_aminoacidos_completos=expand)
            for atom in selected:
                memberships[str(atom.id)].append(cell_label)
        selections["expanded_atom_membership" if expand else "exclusive_atom_membership"] = memberships
    return {
        "cell_count": len(grids),
        "indices": [[cell.i, cell.j, cell.k] for cell in grids],
        "labels": labels,
        **selections,
    }


def exercise_descriptors():
    import pandas as pd
    qcore = load("qcore")

    atoms = [
        qcore.Atomo(1, "CA", "GLY", "A", 1, 0., 0., 0., 10., "C"),
        qcore.Atomo(2, "C", "GLY", "A", 1, 2., 1., 1., 30., "C"),
    ]
    exported = {}
    for expand in (False, True):
        options = ["N", "Y" if expand else "N", "2", "1", "1", "N", "", "", "Y", ""]
        with patch.object(qcore, "_safe_input", side_effect=options), \
             patch.object(qcore, "pymol_available", False), \
             patch.object(pd.DataFrame, "to_csv", autospec=True) as to_csv:
            qcore.subdividir_estrutura_em_grids(atoms, "TASK01")
        frame = to_csv.call_args.args[0]
        exported["expanded" if expand else "geometric"] = frame.to_dict(orient="records")

    degenerate_failure = ""
    try:
        qcore._compute_physical_grid_stats(
            atoms[:1], {axis: (0., 0.) for axis in "xyz"}, 1, 1, 1, 0.5,
        )
    except ZeroDivisionError as error:
        degenerate_failure = f"{type(error).__name__}: {error}"

    bounds = {axis: (0., 0.75) for axis in "xyz"}
    centered_atom = qcore.Atomo(1, "CA", "GLY", "A", 1, 0.375, 0.375, 0.375, 10., "C")
    sampled = qcore._compute_physical_grid_stats([centered_atom], bounds, 1, 1, 1, 0.5)
    return {
        "grid_csv_rows": exported,
        "degenerate_physical_stats_failure": degenerate_failure,
        "union_sample_bounds": bounds,
        "union_sample_voxel_width": 0.5,
        "union_sample_atom": [0.375, 0.375, 0.375],
        "union_sample_physical_stats": sampled[(0, 0, 0)],
    }



def exercise_rounding():
    qcore = load("qcore")
    qcore_alpha = load("qcore_alpha")

    def owners(module, bounds, value, n):
        dimensions = {"x": bounds, "y": (0., 1.), "z": (0., 1.)}
        atom = SimpleNamespace(x=value, y=0.5, z=0.5, sequencia=1)
        return [cell.i for cell in module.calcular_grids(dimensions, n, 1, 1)
                if module.buscar_aminoacidos_no_grid([atom], cell)[0]]

    def compare_indices(n, use_previous_float=False):
        a, b = -0.7, 0.8
        edges = np.linspace(a, b, n + 1)
        x = float(np.nextafter(edges[1], -np.inf) if use_previous_float else edges[1])
        exact_index = int(n * (Fraction(x) - Fraction(a)) // (Fraction(b) - Fraction(a)))
        return {
            "bounds": [a, b],
            "n": n,
            "first_internal_edge": float(edges[1]),
            "probe": x,
            "rounded_edges_index": int(np.searchsorted(edges, x, side="right") - 1),
            "float_arithmetic_index": math.floor((x - a) / ((b - a) / n)),
            "rational_index_of_binary_inputs": exact_index,
        }

    displacement = 9 * 2.0 ** -33
    shift = 2.0 ** 19
    x_original = 1. - displacement
    x_translated = x_original + shift
    near_edge = float(np.nextafter(1., -np.inf))
    scale = 2.0 ** 32
    return {
        "edge_rounding": compare_indices(5),
        "edge_arithmetic_disagreement": compare_indices(2, use_previous_float=True),
        "alpha_maximum": {
            "bounds": [-0.7, 1.],
            "n": 5,
            "x": 1.,
            "last_upper_edge": -0.7 + 5 * ((1. - (-0.7)) / 5),
            "alpha_owners": owners(qcore_alpha, (-0.7, 1.), 1., 5),
            "primary_owners": owners(qcore, (-0.7, 1.), 1., 5),
        },
        "tolerance_translation": {
            "bounds": [0., 2.],
            "n": 2,
            "probe": x_original,
            "translation": shift,
            "offset_from_internal_edge": -displacement,
            "exact_translation_preserved": Fraction(x_translated) - Fraction(x_original) == Fraction(shift),
            "primary_original_owners": owners(qcore, (0., 2.), x_original, 2),
            "primary_translated_owners": owners(qcore, (shift, shift + 2.), x_translated, 2),
        },
        "tolerance_scaling": {
            "bounds": [0., 2.],
            "n": 2,
            "probe": near_edge,
            "scale": scale,
            "primary_original_owners": owners(qcore, (0., 2.), near_edge, 2),
            "primary_scaled_owners": owners(qcore, (0., 2. * scale), near_edge * scale, 2),
        },
        "tolerance_small_width": {
            "bounds": [0., 2e-10],
            "n": 2,
            "probes": [0., 1e-10, 2e-10],
            "primary_owners": [owners(qcore, (0., 2e-10), probe, 2)
                               for probe in (0., 1e-10, 2e-10)],
        },
    }


def audit():
    revisions, blob_paths = source_inventory()
    blobs = {}
    for blob, paths in sorted(blob_paths.items()):
        build_cells, select, label = geometry_namespace(blob)
        blobs[blob] = {
            "paths": sorted(paths),
            "configurations": {
                f"5x{ny}x1": exercise_geometry(build_cells, select, label, (5, ny, 1))
                for ny in (5, 6)
            },
        }
    return {
        "baseline": BASELINE,
        "revision_count": len(revisions),
        "revisions": revisions,
        "blobs": blobs,
        "descriptor_observations": exercise_descriptors(),
        "rounding_observations": exercise_rounding(),
    }


if __name__ == "__main__":
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    result = audit()
    OUTPUT.write_text(json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    print(f"Wrote {OUTPUT.relative_to(ROOT)}")
