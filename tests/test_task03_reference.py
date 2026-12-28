"""Targeted structural agreement and adverse input controls."""
import pytest

from benchmarks.task_03_validate import FIX, load_atoms, crosscheck, evaluate_reference
from qcore_metal import analyze_metals, CoordinationCriteria


@pytest.mark.parametrize("fmt", ["pdb", "cif"])
def test_targeted_chain_a(fmt):
    ref = evaluate_reference()
    result = crosscheck(ref, fmt)
    assert [c["deposited_neighbor_count"] for c in result["centers"]] == [3,4,4,0]
    assert [c["coordination_number"] for c in result["centers"]] == [3,3,4,2]
    assert sum(len(c["contacts"]) for c in ref["centers"]) == 25


def test_proximity_and_ambiguity():
    atoms = load_atoms(FIX/"metal_environments.pdb")
    atoms[1].source_serial = atoms[0].source_serial
    result = analyze_metals(atoms)
    assert any(row["status"] == "ambiguous" for row in result["connectivity"])
    assert result["clusters"][1]["classification"] == "proximity_only"
    with pytest.raises(ValueError):
        analyze_metals(atoms + atoms[:1])


def test_optional_donor_and_unknown():
    atoms = load_atoms(FIX/"metal_environments.pdb")
    atoms[2].deposited_element = "SE"
    assert analyze_metals(atoms)["centers"][0]["coordination_number"] == 3
    with pytest.raises(ValueError):
        CoordinationCriteria(pair_cutoffs={("CU", "?"): 3})


@pytest.mark.parametrize("fmt", ["pdb", "cif"])
def test_tilted_square(fmt):
    center, = analyze_metals(load_atoms(FIX/f"tilted.{fmt}"))["centers"]
    geometry = center["geometry"]
    assert geometry["status"] == "distorted_or_incomplete"
    assert geometry["rankings"][0]["rms_angle_degrees"] == pytest.approx(45 / 6**0.5)
