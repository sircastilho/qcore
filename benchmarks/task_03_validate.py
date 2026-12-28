"""Reproduce the metal-only audit with independently prepared expectations."""
import json
import platform
from hashlib import sha256
from importlib.metadata import version

import qcore
from qcore_metal import analyze_metals, CoordinationCriteria, write_analysis, classify_geometry
from qcore_spatial import make_grid
from benchmarks.task_03_6iqz import ROOT, DATA, evaluate_reference, render, RESULT, DONORS

FIX = ROOT / "benchmarks/synthetic/task_03"
OUT = ROOT / "results"


def load_atoms(path):
    structure = qcore.ler_estrutura_pdb(path.read_text(), path.suffix[1:], path.stem)
    return qcore.converter_estrutura_para_atomos(structure)


def site(atom):
    key = atom["residue_key"]
    return (key["chain"], key["sequence"], key["insertion"], key["component"],
            atom["atom_name"], atom["altloc"])


def crosscheck(reference, fmt):
    atoms = [a for a in load_atoms(DATA / f"6IQZ.{fmt}") if a.cadeia == "A"]
    assert len(atoms) == reference["selection"]["atom_count"]
    result = analyze_metals(atoms)
    assert len(result["centers"]) == 4
    for c, ref in zip(result["centers"], reference["centers"], strict=True):
        assert site(c["metal"]) == ref["metal"]["site"]
        expected = {r["atom"]["site"]: r for r in ref["contacts"]}
        found = {site(n["atom"]): n for n in c["neighbors"]
                 if n["atom"]["deposited_element"] in DONORS and n["distance"] <= 4}
        assert found.keys() == expected.keys()
        assert c["deposited_neighbor_count"] == ref["deposited_count"]
        for key, row in found.items():
            assert abs(row["distance"] - expected[key]["distance_A"]) < 1e-10
            assert bool(row["deposited_records"]) == bool(expected[key]["deposited_PDB_records"])
    return result


def run():
    ref = evaluate_reference()
    write_analysis(RESULT, ref)
    render(ref)
    expected = json.loads((FIX / "expected.json").read_text())
    summary = {"python": platform.python_version(), "versions": {p: version(p) for p in
               ("biopython", "numpy", "matplotlib", "pytest", "nbclient", "reportlab")},
               "fixtures": {}, "sensitivity": {}, "6IQZ": {}}
    for fmt in ("pdb", "cif"):
        path = FIX / f"metal_environments.{fmt}"
        atoms = load_atoms(path)
        grid = make_grid({"x": (-8, 64), "y": (-4, 4), "z": (-4, 4)}, 36, 1, 1)
        result = analyze_metals(atoms, grids=grid)
        assert [int(c["metal"]["source_serial"]) for c in result["centers"]] == expected["metal_serials_model_1"]
        summary["fixtures"][fmt] = sha256(path.read_bytes()).hexdigest()
        write_analysis(OUT / f"task_03_synthetic_{fmt}.json", result)
        real = crosscheck(ref, fmt)
        write_analysis(OUT / f"task_03_6iqz_{fmt}.json", real)
        summary["6IQZ"][fmt] = [[c["metal"]["residue_key"]["sequence"], c["coordination_number"],
                                  c["deposited_neighbor_count"], c["geometry"]["classification"],
                                  len(c["fragment"])] for c in real["centers"]]
    for cutoff in (2.4, 2.6, 2.8, 2.9, 3.0):
        criteria = CoordinationCriteria()
        criteria.pair_cutoffs["CU", "O"] = cutoff
        summary["sensitivity"][str(cutoff)] = analyze_metals(atoms, criteria=criteria)["centers"][0]["coordination_number"]
    summary["square_distortion"] = [classify_geometry([[1,0,0],[0,1,0],[-1,0,0],[0,-1,z]])
                                    for z in (0, 1, 3)]
    write_analysis(OUT / "task_03_validation.json", summary)
    return summary


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
