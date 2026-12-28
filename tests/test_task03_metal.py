"""Independent checks against hand-defined environments and analytic directions."""
import json
from pathlib import Path

import numpy as np
import pytest

import qcore
import qcore_studio
import qcore_metal as metal
from qcore_metal_cli import prompt_metal_coordination
from qcore_spatial import calcular_grids


DATA = Path(__file__).resolve().parents[1] / "benchmarks/synthetic/task_03"
REF = json.loads((DATA / "expected.json").read_text())


def serial(record):
    return int(record["source_serial"])


@pytest.fixture(params=["pdb", "cif"])
def structure(request):
    content = (DATA / f"metal_environments.{request.param}").read_text()
    return qcore.ler_estrutura_pdb(content, request.param, "SYN")


@pytest.fixture
def atoms(structure):
    return qcore.converter_estrutura_para_atomos(structure)


def test_identity_and_environment(atoms):
    result = metal.analyze_metals(atoms)
    assert len(atoms) == REF["selected_atoms_model_1"]
    assert [serial(c["metal"]) for c in result["centers"]] == REF["metal_serials_model_1"]
    assert list(map(serial, result["unclassified_elements"])) == [12]
    cu, other, zinc, iron, calcium, magnesium = result["centers"]
    assert iron["metal"]["residue_key"]["component"] == "HEM"
    assert calcium["metal"]["element"].upper() == "CA"
    assert magnesium["coordination_number"] == 0
    assert other["geometry"]["classification"] is None
    contacts = {serial(n["atom"]): n for n in cu["neighbors"]}
    for key, value in REF["copper_101_distance_A"].items():
        assert contacts[int(key)]["distance"] == pytest.approx(value)
    assert contacts[11]["evidence"] == ["proximity_only"]
    assert contacts[10]["annotation_outside_first_shell"]
    assert contacts[9]["shell"] == "secondary"
    assert contacts[7]["atom"]["altloc"] == "A" and 8 not in contacts
    assert cu["coordination_number"] == 3
    assert zinc["geometry"]["classification"] == "tetrahedral"
    assert zinc["distance_distribution"]["first_shell"] == pytest.approx(
        [REF["tetrahedral_zinc_donor_distance_A"]] * 4)
    assert [a["angle_degrees"] for a in zinc["geometry"]["angles"]] == pytest.approx(
        [REF["tetrahedral_angle_degrees"]] * 6)
    assert iron["geometry"]["classification"] == "square_planar"
    assert sorted(a["angle_degrees"] for a in iron["geometry"]["angles"]) == [90]*4 + [180]*2


def test_deposited_provenance_and_bridge(atoms):
    result = metal.analyze_metals(atoms)
    records = result["connectivity"]
    if atoms[0].source_id.startswith("pdb:"):
        assert {r["record"] for r in records} == {"LINK", "CONECT"}
        assert [r["status"] for r in records].count("unresolved") == 1
    else:
        assert len(records) == 5
        assert all(r["record"] == "metalc" and r["status"] == "resolved" for r in records)
    bridge, nearby = result["metal_pair_relationships"]
    assert bridge["distance"] == 4
    assert list(map(serial, bridge["shared_candidate_atoms"])) == [3]
    assert list(map(serial, bridge["shared_deposited_atoms"])) == [3]
    assert list(map(serial, nearby["metal_atoms"])) == [23, 25]
    assert nearby["distance"] == 3.5
    assert nearby["evidence"] == ["geometric_metal_proximity"]
    assert not nearby["shared_candidate_atoms"]


def test_fragment_and_grid(atoms):
    grid = calcular_grids({"x": (-8, 64), "y": (-3, 3), "z": (-3, 3)}, 72, 1, 1)
    result = metal.analyze_metals(atoms, grids=grid)
    cu = result["centers"][0]
    assert tuple(cu["cells"]["metal"]) == (8, 0, 0)
    assert {c[0] for c in cu["cells"]["coordinating_atoms"]} == {1, 6, 8, 10}
    assert {c[0] for c in cu["cells"]["complete_residues"]} == {1, 4, 6, 8, 10, 11}
    assert {c[0] for c in result["clusters"][0]["cells"]} == {8, 12}
    fragment = metal.extract_environment(atoms, cu)
    assert {int(a.id) for a in fragment} == {1, 3, 4, 5, 6, 7, 9, 10}
    assert set(fragment) < set(metal.extract_environment(atoms, cu, 2))


def test_model_and_conformer(structure):
    second = qcore.converter_estrutura_para_atomos(structure, model_id=1)
    assert len(second) == REF["selected_atoms_model_2"]
    center, = metal.analyze_metals(second)["centers"]
    assert center["metal"]["coordinates"][0] == 100
    assert center["coordination_number"] == 1
    assert all(a["residue_key"]["model"] == 1 for a in center["fragment"])
    alternate = qcore.converter_estrutura_para_atomos(structure, altloc="B")
    cu = metal.analyze_metals(alternate)["centers"][0]
    assert cu["coordination_number"] == 2
    assert 7 not in list(map(serial, cu["fragment"]))


def test_threshold_and_rigid_motion(atoms):
    criteria = metal.CoordinationCriteria()
    criteria.pair_cutoffs["CU", "O"] = 2.9
    assert metal.analyze_metals(atoms, criteria=criteria)["centers"][0]["coordination_number"] == 4
    for a in atoms:
        a.x, a.y, a.z = 10-a.y, a.x-2, a.z+3
    cu = metal.analyze_metals(atoms)["centers"][0]
    assert cu["coordination_number"] == 3
    assert sorted(a["angle_degrees"] for a in cu["geometry"]["angles"]) == [90, 90, 180]


x, y, z = np.eye(3)
triangle = [[np.cos(t), np.sin(t), 0] for t in np.arange(3)*2*np.pi/3]
square = [x, -x, y, -y]


@pytest.mark.parametrize("name, vectors", [
    ("linear", [z, -z]), ("trigonal_planar", triangle),
    ("tetrahedral", [[-1,-1,-1], [-1,1,1], [1,-1,1], [1,1,-1]]),
    ("square_planar", square), ("square_pyramidal", square+[z]),
    ("trigonal_bipyramidal", triangle+[z, -z]), ("octahedral", square+[z, -z]),
])
def test_rotation_and_permutation(name, vectors):
    rng = np.random.default_rng(305)
    rotation, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    rotated = rng.permutation(np.asarray(vectors) @ rotation)
    result = metal.classify_geometry(rotated)
    assert result["classification"] == name
    assert result["rankings"][0]["rms_angle_degrees"] < 2e-6


def test_ambiguous_distorted_and_invalid():
    assert metal.classify_geometry(square, 90)["status"] == "competing_candidates"
    assert metal.classify_geometry([x, y])["status"] == "distorted_or_incomplete"
    with pytest.raises(ValueError):
        metal.classify_geometry([x, x-x])
    with pytest.raises(ValueError):
        metal.CoordinationCriteria(pair_cutoffs={("CU", "N"): -1})


@pytest.mark.parametrize("module", [qcore, qcore_studio])
def test_terminal_export(module, structure, tmp_path):
    atoms = module.converter_estrutura_para_atomos(structure)
    responses = iter(["CU:O:3", "2,1,1", "", str(tmp_path/"center"), "1", str(tmp_path/"frag")])
    prompt_metal_coordination(atoms, lambda _: next(responses), module._export_atoms_cif)
    cu = json.loads((tmp_path/"center.json").read_text())["centers"][0]
    assert cu["coordination_number"] == 4
    mapping = json.loads((tmp_path/"frag.cif.identity.json").read_text())["atoms"]
    assert [(a["residue_key"], a["coordinates"]) for a in mapping] == [
        (a["residue_key"], a["coordinates"]) for a in cu["fragment"]]


@pytest.mark.parametrize("module", [qcore, qcore_studio])
def test_blank_element_potassium_name_is_insufficient(module):
    text = (DATA/"metal_environments.pdb").read_text().replace(" ZN  UNK", " K   UNK")
    parsed = module.ler_estrutura_pdb(text, "pdb", "MISSING")
    atoms = module.converter_estrutura_para_atomos(parsed)
    unknown, = [a for a in atoms if int(a.id) == 12]
    assert unknown.nome.strip() == "K"
    assert unknown not in metal.identify_metals(atoms)
    assert list(map(serial, metal.analyze_metals(atoms)["unclassified_elements"])) == [12]
