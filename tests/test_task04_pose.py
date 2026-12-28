"""Independent scalar references and transformed coordinate integration."""
import cmath
import json
import math
from pathlib import Path
import sys
from types import SimpleNamespace

import numpy as np
import pytest

from benchmarks.task_04_pose import Pose, project
import qcore
import qcore_studio
from qcore_io import load_pymol_model
from qcore_identity import atom_key
from qcore_spatial import make_grid, partition_atoms


def reference(points, angles, pivot, scale, translation):
    # Three independent 2D complex rotations in right-handed planes.
    data = np.array(points, dtype=float) - pivot
    for row in data:
        for (i, j), angle in zip(((1, 2), (2, 0), (0, 1)), angles):
            z = complex(row[i], row[j]) * cmath.rect(1, math.radians(angle))
            row[i], row[j] = z.real, z.imag
    return pivot + data * scale + translation


def test_composition_and_handedness():
    p = Pose(angles=(90, 90, 0))
    np.testing.assert_allclose(p.forward(np.eye(3)), [[0,0,-1],[1,0,0],[0,-1,0]], atol=1e-14)
    np.testing.assert_allclose(p.rotation.T @ p.rotation, np.eye(3), atol=1e-14)
    assert np.linalg.det(p.rotation) == pytest.approx(1)


def test_complex_reference_pose_replay():
    rng = np.random.default_rng(4104)
    for _ in range(64):
        xyz = rng.normal(size=(17,3))
        angles = rng.uniform(-360,360,3)
        pivot, translation = rng.normal(size=(2,3))
        scale = rng.uniform(.25,4)
        expected = reference(xyz, angles, pivot, scale, translation)
        p = Pose(angles=tuple(angles), pivot=tuple(pivot), translation=tuple(translation), scale=scale)
        replay = Pose.from_json(p.to_json())
        for observed, desired in [(p.forward(xyz),expected),(replay.forward(xyz),expected),
                                  (replay.inverse(expected),xyz),(p.forward(pivot),pivot+translation)]:
            np.testing.assert_allclose(observed, desired, atol=1e-12, rtol=0)


@pytest.mark.parametrize("plane,indices", [("xy",[0,1]), ("xz",[0,2]), ("yz",[1,2])])
def test_projection_loses_depth(plane, indices):
    xyz = np.array([[3.,-4.,7.]]*2)
    xyz[1,3-sum(indices)] += 100
    np.testing.assert_array_equal(project(xyz, plane), xyz[:,indices])


@pytest.mark.parametrize("kwargs", [dict(scale=0),dict(scale=-1),dict(scale=float("inf")),
                                    dict(pivot=(0,0,float("nan"))),dict(angles=(1,2))])
def test_invalid_metadata(kwargs):
    with pytest.raises(ValueError):
        Pose(**kwargs)


def coords(atoms):
    return np.array([[a.x,a.y,a.z] for a in atoms])


@pytest.mark.parametrize("module",[qcore,qcore_studio])
def test_grid_export_viewer_consistency(module, tmp_path, monkeypatch):
    path = Path(__file__).resolve().parents[1]/"benchmarks/synthetic/task_03/tilted.pdb"
    atoms = module.converter_estrutura_para_atomos(module.ler_estrutura_pdb(path.read_text(),"pdb","tilted"))
    original = coords(atoms)
    args = dict(angles=(31,-58,82),pivot=(40,0,0),translation=(-39.7,.1,.2),scale=1.2)
    expected = reference(original, **args)
    moved = Pose(**args).transform_atoms(atoms)
    np.testing.assert_array_equal(coords(atoms),original)
    np.testing.assert_allclose(coords(moved),expected,atol=1e-12,rtol=0)
    assert list(map(atom_key,atoms)) == list(map(atom_key,moved))
    grid = make_grid({axis:(-4,4) for axis in "xyz"},4,4,4)
    owners = {atom_key(a):cell for cell,members in partition_atoms(moved,grid).items() for a in members}
    assert [owners[atom_key(a)] for a in atoms] == list(map(tuple,(expected+4)//2))
    monkeypatch.setitem(sys.modules,"chempy",SimpleNamespace(Atom=SimpleNamespace))
    monkeypatch.setitem(sys.modules,"chempy.models",SimpleNamespace(Indexed=lambda:SimpleNamespace(atom=[])))
    loaded = []
    viewer = SimpleNamespace(delete=lambda name:None,load_model=lambda model,name:loaded.extend(model.atom),
                             count_atoms=lambda name:len(loaded),get_model=lambda name:SimpleNamespace(atom=loaded[::-1]))
    mapping = load_pymol_model(viewer,moved,module._export_element)
    by_id = {a.id:a.coord for a in loaded}
    np.testing.assert_allclose([by_id[mapping[atom_key(a)]] for a in atoms],expected,atol=1e-12,rtol=0)
    for fmt,tol in (("pdb",.000500001),("cif",1e-12)):
        file = tmp_path/f"moved.{fmt}"
        getattr(module,f"_export_atoms_{fmt}")(moved,str(file))
        rows = json.loads(Path(str(file)+".identity.json").read_text())["atoms"]
        np.testing.assert_allclose([r["coordinates"] for r in rows],expected,atol=1e-12,rtol=0)
        readback = module.converter_estrutura_para_atomos(module.ler_estrutura_pdb(file.read_text(),fmt,"readback"))
        np.testing.assert_allclose(coords(readback),expected,atol=tol,rtol=0)
