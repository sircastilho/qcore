"""Replay local commit 3f54391 on today's archived PDB with unpadded bounds.

This is a controlled replay. Historical manuscript selections are unknown.
"""
from collections import Counter
from hashlib import sha256

from benchmarks.task_01b_baseline import BASELINE, ROOT, load, source


def baseline():
    legacy = load("qcore")
    raw = (ROOT / "benchmarks/structures/6IQZ/6IQZ.pdb").read_bytes()
    parsed = legacy.ler_estrutura_pdb(raw.decode("ascii"), "pdb", "6IQZ")
    full = legacy.converter_estrutura_para_atomos(parsed)
    result = {}
    for label, atoms in (("all", full), ("A", legacy.filtrar_por_cadeia(full, "A"))):
        bounds = legacy.calcular_dimensoes(atoms)
        for ny in (5, 6):
            cells = []
            hits = Counter()
            for grid in legacy.calcular_grids(bounds, 5, ny, 1):
                inside, _ = legacy.buscar_aminoacidos_no_grid(atoms, grid, False)
                expanded, _ = legacy.buscar_aminoacidos_no_grid(atoms, grid, True)
                hits.update(map(id, inside))
                cells.append({
                    "index": [grid.i, grid.j, grid.k],
                    "geometric": len(inside), "expanded": len(expanded),
                    "geometric_serials": [int(a.id) for a in inside],
                    "expanded_serials": [int(a.id) for a in expanded],
                    "copper": [a.sequencia for a in inside if a.tipo_atomo.upper() == "CU"],
                })
            result[f"{label}_{ny}"] = {
                "commit": BASELINE, "source_sha256": sha256(source("qcore")).hexdigest(),
                "pdb_sha256": sha256(raw).hexdigest(),
                "bounds": {k: list(map(float, v)) for k, v in bounds.items()},
                "atoms": len(atoms), "geometric": sum(hits.values()),
                "nonexclusive_atoms": sum(hits[id(a)] != 1 for a in atoms),
                "expanded": sum(c["expanded"] for c in cells),
                "cells": cells,
            }
    return result
