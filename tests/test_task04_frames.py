"""Adversarial coordinate provenance and box tests."""
from itertools import product
import json
import numpy as np
import pytest
import qcore
import qcore_studio
from benchmarks.task_04_pose import Pose
from qcore_io import export_grid_memberships
from qcore_spatial import make_grid, partition_atoms


@pytest.mark.parametrize("module", [qcore, qcore_studio])
def test_derived_frame(module, tmp_path):
    a = module.Atomo(1,"CA","GLY","A",1,1,0,0,0,"C")
    b, = Pose(angles=(0,0,90)).transform_atoms([a])
    path = tmp_path/"pose.cif"
    module._export_atoms_cif([b],str(path))
    grids = make_grid({axis:(-2,2) for axis in "xyz"},2,1,1)
    cells = partition_atoms([b],grids)
    export_grid_memberships(path,[b],cells,cells)
    for suffix in (".identity.json",".membership.json"):
        data=json.loads((tmp_path/(path.name+suffix)).read_text())
        assert data["coordinate_frame"] == "derived"
        assert data["atoms"][0]["input_xyz"] == [1,0,0]
        pose=Pose.from_json(json.dumps(data["atoms"][0]["pose_history"][0]))
        np.testing.assert_array_equal(pose.inverse(data["atoms"][0]["coordinates"]), [1,0,0])


@pytest.mark.parametrize("module", [qcore, qcore_studio])
def test_box_edges(module,monkeypatch):
    for name in ("VERTEX","BEGIN","END","LINEWIDTH","LINES","COLOR"):
        monkeypatch.setattr(module,name,name,raising=False)
    grids=make_grid({"x":(-1,5),"y":(-3,1),"z":(0,1)},3,2,1)
    for g in grids:
        seq=module.create_cgo_box(g)
        pts=[tuple(seq[i+1:i+4]) for i,v in enumerate(seq) if v=="VERTEX"]
        edges={frozenset(pts[i:i+2]) for i in range(0,len(pts),2)}
        corners=list(product(*g.bounds))
        assert len(pts)==24
        assert edges=={frozenset((p,q)) for p in corners for q in corners if sum(a!=b for a,b in zip(p,q))==1}


def test_precision():
    np.testing.assert_array_equal(Pose(pivot=(1e20,0,0)).forward([1,0,0]),[1,0,0])


def test_file_precision_at_fixed_boundary():
    from benchmarks.task_04_validate import probe
    assert probe()=={"input":[.9999,0],"pdb":[1.,1],"cif":[.9999,0]}
