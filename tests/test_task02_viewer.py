"""Headless contract checks for the local selected-atom viewer bridge."""
import sys
from types import ModuleType, SimpleNamespace

import pytest

from qcore_io import VIEWER_OBJECT, load_pymol_model, viewer_selection


class Viewer:
    def delete(self, name):
        assert name == VIEWER_OBJECT

    def load_model(self, data, name):
        assert name == VIEWER_OBJECT
        self.atoms = list(reversed(data.atom))

    def get_model(self, name):
        assert name == VIEWER_OBJECT
        return SimpleNamespace(atom=self.atoms)

    def count_atoms(self, name):
        return len(self.get_model(name).atom)


def test_local_selection_maps_duplicate_serials_without_fetch(monkeypatch):
    from qcore import Atomo

    chempy = ModuleType("chempy")
    chempy.Atom = SimpleNamespace
    models = ModuleType("chempy.models")
    models.Indexed = lambda: SimpleNamespace(atom=[])
    monkeypatch.setitem(sys.modules, "chempy", chempy)
    monkeypatch.setitem(sys.modules, "chempy.models", models)
    atoms = [
        Atomo(9, "CA", "GLY", "A", 1, 55, 0, 0, 10, "C", modelo=model)
        for model in (0, 1)
    ]
    viewer = Viewer()
    mapping = load_pymol_model(viewer, atoms, lambda atom: "C")
    assert [atom.id for atom in viewer.atoms] == [2, 1]
    assert all(atom.coord == [55, 0, 0] for atom in viewer.atoms)
    assert viewer_selection(atoms[1:], mapping) == f"({VIEWER_OBJECT} and id 2)"
    with pytest.raises(ValueError, match="duplicate canonical"):
        load_pymol_model(viewer, atoms[:1] * 2, lambda atom: "C")
