"""Deposited alternatives must change a single canonical residue at a time."""
from benchmarks.conformations12d import PDB, calculate
from qcore_identity import read_structure, residue_key
from qcore_conformations import single_alternates


def test_single_site_switch_preserves_other_rows():
    cases = single_alternates(read_structure(PDB.read_text(), "pdb", PDB.name))
    meta, baseline = next(cases)
    assert meta["site"] is None
    previous = {a.source_row for a in baseline}
    for _ in range(2):
        change, atoms = next(cases)
        original = set(change["previous_rows"])
        replacement = set(change["replacement_rows"])
        assert original != replacement
        for group, rows, choice in [(baseline, original, "before"), (atoms, replacement, "after")]:
            switched = [a for a in group if residue_key(a)._asdict() == change["site"]]
            assert {a.source_row for a in switched} == rows
            assert {a.altloc for a in switched if a.altloc} == {change[choice]}
        assert previous - original == {a.source_row for a in atoms} - replacement
        assert len(atoms) == len({a.source_row for a in atoms})


def test_deposited_default_routes():
    _, atoms = next(single_alternates(read_structure(PDB.read_text(), "pdb", PDB.name)))
    paths, edges = calculate([a for a in atoms if a.component_class in ("standard_amino_acid", "metal_ion")])
    assert len(edges) == 2286
    assert [len(p) - 1 for p in paths["LYS408"]] == [4, 4]
