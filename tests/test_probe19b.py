"""Reconstruct top entries with a direct cylinder filter in source coordinates."""
import json
from pathlib import Path

import numpy as np
from scipy.spatial.transform import Rotation

from qcore_workflow import selection, coordinates


def test_winning_tips_and_cover():
    archive = json.loads(Path("results/task_19B/results.json").read_text())
    atoms,_ = selection("benchmarks/structures/6IQZ/6IQZ.pdb",scope="protein-metals")
    xyz = coordinates(atoms)
    xyz -= xyz.mean(axis=0)
    is_cu = np.array([a.tipo_atomo.upper()=="CU" for a in atoms])
    assert is_cu.sum()==4
    for group in archive["groups"].values():
        assert group["abstain"] == (group["distinct"]>1)
        for row in group["winners"].values():
            p = Rotation.from_quat([row["r"+k] for k in "xyzw"]).apply(xyz)
            p[:,:2] += [row["x"],row["y"]]
            for tip,label in zip(archive["tips_nm"],row["tips"].split(),strict=True):
                ids = np.where((np.linalg.norm(p[:,:2]-tip,axis=1)<=.35)&~is_cu)[0]
                if not len(ids):
                    assert label=="missing"
                    continue
                atom = atoms[max(ids,key=lambda i:p[i,2])]
                assert label == atom.residuo+str(atom.sequencia)
            for i,item in zip(np.flatnonzero(is_cu),row["copper"],strict=True):
                mask = (~is_cu)&(np.linalg.norm(p[:,:2]-p[i,:2],axis=1)<=.35)&(p[:,2]>p[i,2])
                assert mask.sum()==item["count"]
                assert atoms[i].source_row==item["source_row"]
