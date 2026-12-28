"""Reproduce the frozen structural baseline and record the selected fixture populations."""
from collections import Counter
from contextlib import redirect_stdout, redirect_stderr
from hashlib import sha256
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
import json

from .task_01b_baseline import BASELINE, ROOT, load

FIXTURES = ROOT / "benchmarks/synthetic/task_02"


def evaluate():
    from qcore_identity import atom_key, residue_key
    from qcore_spatial import expand_memberships, partition_atoms

    with redirect_stdout(StringIO()), redirect_stderr(StringIO()):
        import qcore
        old = load("qcore")
        fixture = (FIXTURES / "adversarial.pdb").read_text()
        legacy_model = old.converter_estrutura_para_atomos(old.ler_estrutura_pdb(fixture, "pdb", "TASK02"))
        legacy_cif = old.ler_estrutura_pdb((FIXTURES / "adversarial.cif").read_text(), "cif", "TASK02")
    expected = json.loads((FIXTURES / "expected.json").read_text())
    records = {}
    for format in ("pdb", "cif"):
        text = (FIXTURES / f"adversarial.{format}").read_text()
        parsed = qcore.ler_estrutura_pdb(text, format, "TASK02")
        first = qcore.converter_estrutura_para_atomos(parsed)
        second = qcore.converter_estrutura_para_atomos(parsed, model_id=1)
        assert sorted(atom.x for atom in first) == expected["first_model_x"]
        assert sorted(atom.x for atom in second) == expected["second_model_x"]
        limits = {"x": (-8, 8), "y": (0, 0), "z": (0, 0)}
        grid = qcore.calcular_grids(limits, 2, 1, 1)
        geometry = partition_atoms(first, grid)
        expanded = expand_memberships(first, geometry)
        records[format] = {
            "selected_model_zero_x": sorted(atom.x for atom in first),
            "selected_model_one_x": sorted(atom.x for atom in second),
            "unique_atoms_across_models": len({atom_key(atom) for atom in first + second}),
            "unique_first_model_residues": len({residue_key(atom) for atom in first}),
            "selected_residue_names": sorted({atom.residuo for atom in first}),
            "geometric_counts": list(map(len, geometry.values())),
            "expanded_counts": list(map(len, expanded.values())),
            "expanded_association_total": sum(map(len, expanded.values())),
            "geometry_preserves_each_atom_once": Counter(map(atom_key, first)) == Counter(
                atom_key(atom) for group in geometry.values() for atom in group
            ),
            "polymer_gly7_conformer_labels": [[atom.nome, atom.altloc] for atom in first
                                               if atom.x in (-2, -1, 2)],
            "contact_pairs_between_models": sum(
                a.modelo != b.modelo for a, b, _ in qcore.buscar_por_distancia(first + second, 100.0)
            ),
        }
    # Round-trip chemistry and coordinates through the normal export surfaces.
    with TemporaryDirectory() as directory:
        pdb_path = Path(directory) / "selected.pdb"
        qcore._export_atoms_pdb(first + second, str(pdb_path))
        pdb_map = json.loads(Path(str(pdb_path) + ".identity.json").read_text())
        cif_path = Path(directory) / "selected.cif"
        qcore._export_atoms_cif(first, str(cif_path))
        cif_map = json.loads(Path(str(cif_path) + ".identity.json").read_text())
        exported = qcore.converter_estrutura_para_atomos(
            qcore.ler_estrutura_pdb(cif_path.read_text(), "cif", "ROUNDTRIP")
        )
        ligand = next(atom for atom in exported if atom.x == 6)
        actual_alias = {"auth_asym_id": ligand.author_chain, "label_asym_id": ligand.label_chain,
                        "auth_atom_id": ligand.author_atom, "label_atom_id": ligand.label_atom}
        assert actual_alias == expected["mmcif_ligand_alias"]
        exports = {"pdb_identity_rows_two_models": len(pdb_map["atoms"]),
                   "mmcif_identity_rows_selected_model": len(cif_map["atoms"]),
                   "mmcif_roundtrip_ligand_identifiers": actual_alias}
    return {
        "baseline_revision": BASELINE,
        "baseline_pdb_atoms_across_models": len(legacy_model),
        "baseline_pdb_first_three": [[a.nome, a.altloc, a.x] for a in legacy_model[:3]],
        "baseline_mmcif_rejected": legacy_cif is None,
        "fixture_sha256": {path.name: sha256(path.read_bytes()).hexdigest()
                           for path in sorted(FIXTURES.iterdir()) if path.is_file()},
        "corrected": records,
        "exports": exports,
    }


def main():
    result = evaluate()
    path = ROOT / "results/task_02_identity.json"
    path.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
