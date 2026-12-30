"""Synthetic orientation controls. Run from the repository root."""
import csv
import json
from pathlib import Path

import numpy as np
from scipy.spatial import Delaunay
from scipy.spatial.transform import Rotation

from benchmarks.access19b import cover
from benchmarks.labels19b import alternative
from qcore_identity import residue_key
from qcore_maps import load_map
from qcore_orientation import search
from qcore_surface import Surface, score
from qcore_workflow import coordinates, preference_inputs, selection

OUT = Path("results/task_19B")
MODELS = dict(outline=[0,0,0,0], hydro=[1.5,0,0,0], negative=[0,0,3,0],
              positive=[0,0,-3,0], combined=[1.5,0,3,0], reversed=[1.5,0,-3,0],
              patch=[0,1.5,3,0], histidine=[1.5,0,0,3], weak=[.5,0,1,0],
              strong=[4.5,0,9,0])
CENTER = np.array([.2,-.3])
TIPS = CENTER + .1*np.array([[0,0],[1,0],[-1,0],[0,1],[0,-1]])
ANGLES = [[17,-33,62],[48,29,-110],[129,15,-8]]


def moved(xyz, pose):
    p = xyz @ np.array(pose["rotation"]).T
    p[:,:2] += pose["center_xy_nm"]
    p[:,2] -= p[:,2].min()
    return p


def entries(p, amino, names):
    answers = []
    for tip in TIPS:
        dx, dy = (p[:,:2]-tip).T
        ids = np.flatnonzero(amino & (dx*dx+dy*dy <= .35**2))
        answers.append(names[ids[p[ids,2].argmax()]] if ids.size else "missing")
    return answers


def summarize(rows, truth, poses, xyz, atoms):
    winners = {}
    for model,(a,b,c,d) in MODELS.items():
        values = [r["iou"]+a*r["h"]+b*r["patch"]+c*r["q"]+d*r["alt"] for r in rows]
        order = sorted(range(len(rows)),key=values.__getitem__,reverse=True)
        i = order[0]
        first = next((k for k,j in enumerate(order,1) if rows[j]["entry"]==truth[0]),None)
        winners[model] = dict(**rows[i],total=values[i],first_match=first,
                              ties=values.count(values[i]),margin=values[i]-values[order[1]],
                              copper=cover(atoms,moved(xyz,poses[i])))
    unique = {r["entry"] for r in rows}
    return dict(truth=truth[0],truth_tips=truth,count=len(rows),distinct=len(unique),
                abstain=len(unique)!=1 or "missing" in unique,
                matches=sum(r["entry"]==truth[0] for r in rows),winners=winners)


def run():
    data = Path("benchmarks/synthetic/task_11")
    source = load_map(data/"footprint.csv",**json.loads((data/"profile.json").read_text()))
    spec = json.loads((data/"surface.json").read_text())
    surface = Surface(**spec["surface"])
    atoms,_ = selection("benchmarks/structures/6IQZ/6IQZ.pdb",scope="protein-metals")
    xyz = coordinates(atoms)
    xyz -= xyz.mean(axis=0)
    amino = np.array([a.component_class=="standard_amino_acid" for a in atoms])
    names = [k.component+str(k.sequence)+k.insertion for k in map(residue_key,atoms)]
    labels = preference_inputs(atoms)
    area,h,q = (labels[k] for k in ("areas","hydrophobic","charges"))
    alt = alternative(atoms,q)
    y,x = np.indices(source.values.shape)
    pixels = np.column_stack((x.ravel()-50,50-y.ravel()))*.1
    groups = {}
    OUT.mkdir(parents=True,exist_ok=True)
    writer = None
    with (OUT/"candidates.csv.tmp").open("w",newline="") as stream:
        for case,angles in zip("ABC",ANGLES):
            R = Rotation.from_euler("xyz",angles,degrees=True).as_matrix()
            p = xyz@R.T
            p[:,:2] += CENTER
            truth = entries(p,amino,names)
            mask = (Delaunay(p[:,:2]).find_simplex(pixels)>=0).reshape(x.shape)
            control = search(source,xyz,target=mask,rotations=R[None],tolerance=.1)
            assert control["best_iou"]==1
            for n in (128,512):
                trial = search(source,xyz,target=mask,samples=n,seed=11,tolerance=.1)
                extra = [dict(t,rotation_index=n) for t in control["poses"]]
                augmented = sorted(extra+[t for t in trial["poses"] if t["iou"]>=.9],
                                   key=lambda t:(-t["iou"],t["rotation_index"]))
                for suffix,poses in [("",trial["poses"]),("plus",augmented)]:
                    group = f"{case}{n}{suffix}"
                    rows = []
                    for i,t in enumerate(poses):
                        z = moved(xyz,t)
                        contact = area/area.sum()*np.exp(-z[:,2]/.5)
                        patch = score(z,area,h,q,surface,iou=t["iou"],weights=spec["weights"])
                        tips = entries(z,amino,names)
                        rot = Rotation.from_matrix(t["rotation"])
                        rx,ry,rz,rw = rot.as_quat()
                        deg = np.degrees((rot*Rotation.from_matrix(R).inv()).magnitude())
                        u,v = t["center_xy_nm"]
                        row = dict(group=group,id=i,rotation_index=t["rotation_index"],
                                   x=u,y=v,shift=np.linalg.norm([u,v]-CENTER),
                                   rx=rx,ry=ry,rz=rz,rw=rw,deg=deg,iou=t["iou"],
                                   h=contact@h,patch=2*patch["hydrophobic"],q=contact@q,
                                   alt=contact@alt,entry=tips[0],tips=" ".join(tips))
                        assert abs(row["iou"]+1.5*row["patch"]+3*row["q"]-patch["total"])<1e-12
                        if writer is None:
                            writer = csv.DictWriter(stream,fieldnames=list(row),lineterminator="\n")
                            writer.writeheader()
                        writer.writerow(row)
                        rows.append(row)
                    groups[group] = summarize(rows,truth,poses,xyz,atoms)
    result = dict(models=MODELS,angles=ANGLES,tips_nm=TIPS.tolist(),groups=groups)
    (OUT/"results.json.tmp").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    for name in ("candidates.csv", "results.json"):
        (OUT/(name+".tmp")).replace(OUT/name)


if __name__=="__main__":
    run()
