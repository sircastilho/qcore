"""Independent site controls for the Task 19B histidine scenario."""
from types import SimpleNamespace

import numpy as np
import pytest

from benchmarks.labels19b import alternative
from qcore_workflow import selection


def site(name, x, chain="A"):
    return SimpleNamespace(nome=name, x=x, y=0, z=0, cadeia=chain,
                           sequencia=1, icode="", residuo="HIS",
                           component_class="standard_amino_acid", tipo_atomo="N")


def test_proximity_guard_and_incomplete_pairs():
    cu = site("CU", 0)
    cu.tipo_atomo = "Cu"
    atoms = [cu, site("ND1", 3), site("NE2", 5),
             site("ND1", 3.01, "B"), site("NE2", 5, "B"),
             site("ND1", 6, "C")]
    q = np.zeros(len(atoms))
    np.testing.assert_array_equal(alternative(atoms, q), [0, 0, 0, 1, 1, 0])
    assert not q.any()
    with pytest.raises(ValueError, match="copper"):
        alternative(atoms[1:], q[1:])
    with pytest.raises(ValueError, match="label"):
        alternative(atoms, q[1:])


def test_selected_histidines():
    atoms, _ = selection("benchmarks/structures/6IQZ/6IQZ.pdb", scope="protein-metals")
    labels = alternative(atoms, np.zeros(len(atoms)))
    changed = [(a.sequencia, a.nome) for a, value in zip(atoms, labels) if value]
    assert sorted(changed) == [(n, atom) for n in (48, 139, 205, 262, 445, 465)
                               for atom in ("ND1", "NE2")]
