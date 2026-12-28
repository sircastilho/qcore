"""Independent synthetic comparisons for the molecular identity workflows."""
from collections import Counter
import csv
import json
from pathlib import Path

from Bio.PDB.MMCIF2Dict import MMCIF2Dict
import pytest

import qcore
import qcore_studio
from qcore_identity import atom_key, residue_key
from qcore_spatial import expand_memberships, partition_atoms


FIXTURES = Path(__file__).resolve().parents[1] / "benchmarks" / "synthetic" / "task_02"
EXPECTED = json.loads((FIXTURES / "expected.json").read_text())


def structure(module, filename, label="TASK02"):
    path = FIXTURES / filename
    parsed = module.ler_estrutura_pdb(path.read_text(), path.suffix[1:], label)
    assert parsed is not None
    return parsed


@pytest.mark.parametrize("module", [qcore, qcore_studio])
@pytest.mark.parametrize("format", ["pdb", "cif"])
def test_paired_formats_select_one_model_deterministically(module, format):
    parsed = structure(module, f"adversarial.{format}")
    first = module.converter_estrutura_para_atomos(parsed)
    second = module.converter_estrutura_para_atomos(parsed, model_id=1)
    assert sorted(atom.x for atom in first) == EXPECTED["first_model_x"]
    assert sorted(atom.x for atom in second) == EXPECTED["second_model_x"]
    assert len({atom_key(atom) for atom in [*first, *second]}) == len(first) + len(second)
    assert [atom_key(atom) for atom in first] == [
        atom_key(atom) for atom in module.converter_estrutura_para_atomos(parsed)
    ]
    # PDB intentionally reuses these serials across models.
    if format == "pdb":
        assert {atom.id for atom in first} & {atom.id for atom in second} == {1, 2}


@pytest.mark.parametrize("format", ["pdb", "cif"])
def test_whole_residue_selection_keeps_one_conformer_and_identity(format):
    atoms = qcore.converter_estrutura_para_atomos(structure(qcore, f"adversarial.{format}"))
    by_x = {atom.x: atom for atom in atoms}
    nucleus = by_x[-2]
    selected = {atom.nome: atom.altloc for atom in atoms if residue_key(atom) == residue_key(nucleus)}
    assert selected == {"N": "", "CA": "A", "C": "A"}
    # Same author numbering, same residue name, differing hetero flag or insertion.
    assert len({residue_key(by_x[x]) for x in [-2, 3, 4, -3]}) == 4
    assert by_x[-6].residuo == "SER"
    assert by_x[5].residuo == "FE" and by_x[6].residuo == "HEM"
    assert by_x[7].residuo == "HOH" and by_x[8].residuo == "MSE"

    limits = {"x": (-8, 8), "y": (0, 0), "z": (0, 0)}
    geometric = partition_atoms(atoms, qcore.calcular_grids(limits, 2, 1, 1))
    assert Counter(atom_key(atom) for cell in geometric.values() for atom in cell) == Counter(map(atom_key, atoms))
    expanded = expand_memberships(atoms, geometric)
    crossing = {atom_key(by_x[x]) for x in EXPECTED["gly_polymer_first_model_residue_x"]}
    assert crossing <= {atom_key(atom) for atom in expanded[(0, 0, 0)]}
    assert crossing <= {atom_key(atom) for atom in expanded[(1, 0, 0)]}
    assert atom_key(by_x[3]) not in {atom_key(atom) for atom in expanded[(0, 0, 0)]}


def test_pdb_missing_occupancy_keeps_known_alternate():
    atoms = qcore.converter_estrutura_para_atomos(structure(qcore, "missing_occupancy.pdb"))
    assert [(atom.altloc, atom.ocupacao, atom.x) for atom in atoms] == [("A", 0.5, -4.0)]


def test_distinct_mmcif_label_namespaces_remain_distinct_with_same_author_ids():
    atoms = qcore.converter_estrutura_para_atomos(structure(qcore, "author_collision.cif"))
    assert len(atoms) == 2
    assert {(atom.cadeia, atom.sequencia, atom.residuo, atom.nome) for atom in atoms} == {("A", 42, "GLY", "CA")}
    assert len({residue_key(atom) for atom in atoms}) == 2
    assert len({atom_key(atom) for atom in atoms}) == 2
    assert len(qcore.filtrar_por_cadeia(atoms, "auth:A")) == 2
    assert [atom.x for atom in qcore.filtrar_por_cadeia(atoms, "label:X2")] == [2.0]
    assert not qcore.filtrar_por_cadeia(atoms, "label:x2")


def test_source_identity_tracks_local_content_despite_same_public_label(tmp_path):
    raw = (FIXTURES / "adversarial.pdb").read_text()
    a = qcore.converter_estrutura_para_atomos(qcore.ler_estrutura_pdb(raw, "pdb", "6IQZ"))
    b = qcore.converter_estrutura_para_atomos(qcore.ler_estrutura_pdb(raw.replace("  -2.000", "  -2.500"), "pdb", "6IQZ"))
    assert len(a) == len(b) == 12
    assert {atom_key(atom) for atom in a}.isdisjoint(atom_key(atom) for atom in b)
    contacts = qcore.buscar_por_distancia(a + b, 100.0)
    assert contacts
    assert all(left.source_id == right.source_id for left, right, _ in contacts)
    for write, suffix in ((qcore._export_atoms_pdb, "pdb"), (qcore._export_atoms_cif, "cif")):
        dest = tmp_path / f"mixed.{suffix}"
        with pytest.raises(ValueError, match="source"):
            write(a + b, str(dest))
        assert not dest.exists()


def test_mmcif_export_preserves_author_and_label_fields_and_coordinates(tmp_path):
    atoms = qcore.converter_estrutura_para_atomos(structure(qcore, "adversarial.cif"))
    dest = tmp_path / "selected.cif"
    qcore._export_atoms_cif(atoms, str(dest))
    fields = MMCIF2Dict(str(dest))
    source_row = fields["_atom_site.Cartn_x"]
    ligand = next(i for i, x in enumerate(source_row) if float(x) == 6)
    for key, value in EXPECTED["mmcif_ligand_alias"].items():
        assert fields[f"_atom_site.{key}"][ligand] == value
    parsed = qcore.ler_estrutura_pdb(dest.read_text(), "cif", "ROUNDTRIP")
    roundtrip = qcore.converter_estrutura_para_atomos(parsed)
    expected = Counter((atom.x, atom.y, atom.z, atom.altloc, atom.hetflag, atom.icode) for atom in atoms)
    assert Counter((a.x, a.y, a.z, a.altloc, a.hetflag, a.icode) for a in roundtrip) == expected
    assert len(json.loads(Path(str(dest) + ".identity.json").read_text())["atoms"]) == len(atoms)


@pytest.mark.parametrize("format", ["xyz", "annot", "extxyz"])
def test_xyz_exports_keep_each_residue_and_trace_every_coordinate_frame(tmp_path, format):
    parsed = structure(qcore, "adversarial.pdb")
    atoms = qcore.converter_estrutura_para_atomos(parsed)
    index = qcore.export_residues_to_xyz(atoms, "LOCAL", str(tmp_path), make_stack=True, fmt=format)
    with open(index) as handle:
        files = list(csv.DictReader(handle))
    unique_residues = {residue_key(atom) for atom in atoms}
    assert len(files) == len(unique_residues) == 10
    assert len({item["XYZ_File"] for item in files}) == len(files)
    paths = {Path(item["XYZ_File"]) for item in files}
    assert sum(int(path.read_text().splitlines()[0]) for path in paths) == len(atoms)
    for path in paths:
        metadata = json.loads(Path(str(path) + ".identity.json").read_text())
        assert len(metadata["atoms"]) == int(path.read_text().splitlines()[0])
        assert [item["row"] for item in metadata["atoms"]] == list(range(1, len(metadata["atoms"]) + 1))
        assert {tuple(row["coordinates"]) for row in metadata["atoms"]} == {
            tuple(map(float, line.split()[1:4])) for line in path.read_text().splitlines()[2:]
        }
        assert len({(json.dumps(row["residue_key"], sort_keys=True), row["atom_name"], row["altloc"])
                    for row in metadata["atoms"]}) == len(metadata["atoms"])
    stack = Path(files[0]["Stack_File"])
    stacked = json.loads(Path(str(stack) + ".identity.json").read_text())
    assert len(stacked["atoms"]) == len(atoms)
    assert metadata["coordinate_frame"] == "original"
    assert stacked["coordinate_frame"] == "recentered_stack"
    assert {tuple(row["coordinates"]) for row in stacked["atoms"]} == {(a.x, a.y, a.z) for a in atoms}
    for line, row in zip(stack.read_text().splitlines()[2:], stacked["atoms"], strict=True):
        assert tuple(map(float, line.split()[1:4])) == pytest.approx(row["exported_xyz"])


def test_explicit_alternate_preserves_excluded_row_provenance_and_missing_occupancy():
    parsed = structure(qcore, "missing_occupancy.pdb")
    selected, = qcore.converter_estrutura_para_atomos(parsed, altloc="B")
    assert (selected.x, selected.altloc, selected.ocupacao) == (-5.0, "B", None)
    provenance = selected.conformer_provenance
    assert provenance["choice"] == "B"
    assert provenance["mode"] == "explicit"
    assert provenance["alternate_occupancy_unknown"]
    assert not provenance["alternate_atom_coverage_differs"]
    assert [(note["name"], note["altloc"], note["occupancy"]) for note in provenance["excluded_sites"]] == [
        ("CA", "A", 0.5)
    ]
    with pytest.raises(ValueError, match="Alternate"):
        qcore.converter_estrutura_para_atomos(parsed, altloc="Z")

    text = (FIXTURES / "missing_occupancy.pdb").read_text()
    lines = text.splitlines(keepends=True)
    lines[1] = lines[1][:12] + " C  " + lines[1][16:]
    incomplete = qcore.ler_estrutura_pdb("".join(lines), "pdb", "INCOMPLETE")
    picked, = qcore.converter_estrutura_para_atomos(incomplete, altloc="B")
    assert (picked.nome, picked.altloc) == ("C", "B")
    assert picked.conformer_provenance["alternate_atom_coverage_differs"]


@pytest.mark.parametrize("format", ["pdb", "cif"])
def test_component_annotations_keep_metal_cofactor_water_and_modified_residues(format):
    atoms = qcore.converter_estrutura_para_atomos(structure(qcore, f"adversarial.{format}"))
    classes = {atom.x: atom.component_class for atom in atoms}
    assert {key: classes[key] for key in [-2, 3, 5, 6, 7, 8]} == {
        -2: "standard_amino_acid",
        3: "ligand",
        5: "metal_ion",
        6: "cofactor",
        7: "water",
        8: "modified_amino_acid",
    }


def test_pdb_export_preserves_two_model_payload_and_original_serials_in_sidecar(tmp_path):
    parsed = structure(qcore, "adversarial.pdb")
    first = qcore.converter_estrutura_para_atomos(parsed)
    second = qcore.converter_estrutura_para_atomos(parsed, model_id=1)
    dest = tmp_path / "selected.pdb"
    qcore._export_atoms_pdb([*first, *second], str(dest))
    roundtrip = qcore.ler_estrutura_pdb(dest.read_text(), "pdb", "ROUNDTRIP")
    for model, originals in enumerate((first, second)):
        atoms = qcore.converter_estrutura_para_atomos(roundtrip, model_id=model)
        canonical_short = lambda a: (a.x, a.y, a.z, a.cadeia, a.sequencia, a.icode, a.altloc, a.hetflag, a.nome)
        assert Counter(map(canonical_short, atoms)) == Counter(map(canonical_short, originals))
    sidecar = json.loads(Path(str(dest) + ".identity.json").read_text())
    model_serials = {(row["residue_key"]["model"], row["source_serial"]) for row in sidecar["atoms"]}
    assert {(0, "1"), (1, "1"), (0, "2"), (1, "2")} <= model_serials


def test_contacts_remain_within_model_and_distinguish_polymer_from_same_number_hetero():
    parsed = structure(qcore, "adversarial.pdb")
    first = qcore.converter_estrutura_para_atomos(parsed)
    second = qcore.converter_estrutura_para_atomos(parsed, model_id=1)
    contacts = qcore.buscar_por_distancia([*first, *second], 100.0, exclude_same_residue=True)
    assert contacts
    assert all(a.modelo == b.modelo for a, b, _ in contacts)
    distances = {frozenset((a.x, b.x)): distance for a, b, distance in contacts}
    assert distances[frozenset((-1.0, 3.0))] == pytest.approx(4.0)
    assert frozenset((-2.0, -1.0)) not in distances


def test_coordinate_box_expansion_uses_canonical_residue_key():
    atoms = qcore.converter_estrutura_para_atomos(structure(qcore, "adversarial.pdb"))
    selected, _ = qcore.buscar_por_intervalo_simultaneo(atoms, (-2, 0, 0), (-2, 0, 0), True)
    assert sorted(atom.x for atom in selected) == EXPECTED["gly_polymer_first_model_residue_x"]


def test_csv_and_membership_sidecar_record_original_identity_and_scope(tmp_path, monkeypatch):
    atoms = qcore.converter_estrutura_para_atomos(structure(qcore, "adversarial.cif"))
    path = tmp_path / "atoms.csv"
    qcore.exportar_resultados(atoms, str(path), "csv", "full")
    with path.open() as handle:
        rows = list(csv.DictReader(handle))
    ligand = next(row for row in rows if float(row["X"]) == 6.0)
    identity = json.loads(ligand["Canonical_Atom"])
    assert identity["residue_key"]["author_chain"] == "A"
    assert identity["residue_key"]["label_chain"] == "H"
    assert identity["author_atom"] == "C1"
    assert identity["label_atom"] == "CL"

    from test_task01b_production import export_grid_csv

    grid_path = tmp_path / "grid.csv"
    grid = export_grid_csv(monkeypatch, qcore, atoms, grid_path, expand=True)
    assert [(int(row["geometric_atoms"]), int(row["expanded_atoms"])) for row in grid] == [(5, 6), (7, 9)]
    membership = json.loads(Path(str(grid_path) + ".membership.json").read_text())
    source, = membership["sources"].values()
    assert source["connectivity"]["_struct_conn.conn_type_id"] == ["metalc"]
    assert Counter(row for cell in membership["cells"] for row in cell["geometric_rows"]) == Counter(range(1, 13))
    atoms_by_row = {row["row"]: row for row in membership["atoms"]}
    overlap = set(membership["cells"][0]["expanded_rows"]) & set(membership["cells"][1]["expanded_rows"])
    assert sorted(atoms_by_row[row]["coordinates"][0] for row in overlap) == EXPECTED["gly_polymer_first_model_residue_x"]


@pytest.mark.parametrize("entry", ["qcore.py", "qcore_studio.py"])
def test_headless_entry_point_analyzes_only_explicit_second_model(tmp_path, entry):
    import os
    import subprocess
    import sys

    root = FIXTURES.parents[2]
    output = tmp_path / "second.csv"
    answers = ["2", "2", str(FIXTURES / "adversarial.pdb"), "1", "6", "N", "Y", "2", "1", "1", "N",
               "", "", "Y", str(output), "", "N", "19", ""]
    env = {key: value for key, value in os.environ.items() if key not in {"DISPLAY", "WAYLAND_DISPLAY"}}
    completed = subprocess.run([sys.executable, "-B", str(root / entry)], input="\n".join(answers),
                               env=env, cwd=tmp_path, capture_output=True, text=True, timeout=12, check=True)
    assert "Available model indices" in completed.stdout
    manifest = json.loads(Path(str(output) + ".membership.json").read_text())
    assert [row["coordinates"][0] for row in manifest["atoms"]] == EXPECTED["second_model_x"]
    assert {row["residue_key"]["model"] for row in manifest["atoms"]} == {1}
    assert all(len(cell["geometric_rows"]) == 1 and len(cell["expanded_rows"]) == 2 for cell in manifest["cells"])


def test_pdb_export_rejects_aliases_that_collapse_outside_mmcif(tmp_path):
    atoms = qcore.converter_estrutura_para_atomos(structure(qcore, "author_collision.cif"))
    destination = tmp_path / "ambiguous.pdb"
    with pytest.raises(ValueError, match="mmCIF"):
        qcore._export_atoms_pdb(atoms, str(destination))
    assert not destination.exists()
