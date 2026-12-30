"""Rigid plane orientation sensitivity. No map, adsorption energy or rate."""
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.spatial.transform import Rotation
from qcore_surface import Surface, score
from qcore_workflow import selection, coordinates, preference_inputs
from benchmarks.joint11e import PDB, summarize


def run():
    atoms, info = selection(PDB, scope="protein-metals")
    assert info["sha256"]=="bcb739d4124313fc95b68163e91b044ef8089352d53f95ed5d4a1a90edd8790a"
    lookup, routes = summarize(atoms)
    labels = preference_inputs(atoms)
    xyz = coordinates(atoms)
    center = xyz.mean(0)
    amino = np.array([a.component_class=="standard_amino_acid" for a in atoms])
    poses = []
    for i,R in enumerate(np.concatenate(([np.eye(3)],Rotation.random(255,random_state=116).as_matrix()))):
        points = (xyz-center)@R.T
        points[:,2] -= points[:,2].min()
        assert np.allclose(points@R-(points@R).mean(0),xyz-center,atol=1e-12,rtol=0)
        choices = np.flatnonzero(amino & (np.linalg.norm(points[:,:2],axis=1)<=.35))
        a = int(choices[np.argmax(points[choices,2])]) if choices.size else None
        entry = lookup[a] if a is not None else None
        options = dict(Hydrophobic=Surface(hydrophobicity=1), Negative=Surface(charge=-1),
                       Positive=Surface(charge=1), Mixed=Surface(charge=-1,hydrophobicity=1))
        scores = {key:score(points,surface=value,**labels)["total"] for key,value in options.items()}
        assert scores["Positive"] == -scores["Negative"]
        assert abs(scores["Mixed"]-scores["Hydrophobic"]-scores["Negative"])<1e-14
        poses.append(dict(id=i,R=R.tolist(),entry=entry,row=atoms[a].source_row if entry else None,
                          hops=routes[entry]["hops"] if entry else None,count=routes[entry]["count"] if entry else None,
                          scores=scores))
    assert all(p["entry"] for p in poses)
    groups = {"Unweighted":poses}
    for key in options:
        groups[key] = sorted(poses,key=lambda p:-p["scores"][key])[:16]
    fig,ax = plt.subplots(figsize=(8,2.8),layout="constrained")
    for j,(key,rows) in enumerate(groups.items()):
        vals,n = np.unique([p["hops"] for p in rows],return_counts=True)
        ax.scatter(vals,[j]*len(n),s=900*n/len(rows),color="#00776f" if j else "#142e45")
        p=rows[0]
        print(key,len(set(x["entry"] for x in rows)),min(vals),max(vals),p["id"],p["entry"],p["hops"],p["count"])
    ax.set(yticks=range(len(groups)),yticklabels=groups.keys(),xlabel="Minimum hops from upper disk entry to Cu601",ylim=(4.6,-.6))
    ax.spines[["right","top"]].set_visible(False)
    out=Path("figures/task_11F")
    out.mkdir(exist_ok=True,parents=True)
    fig.savefig(out/"pose.pdf")
    plt.close(fig)
    out=Path("results/task_11F")
    out.mkdir(exist_ok=True,parents=True)
    data=dict(info=info,seed=116,center_nm=center.tolist(),radius_nm=.35,decay_nm=.5,cutoff_A=4.,
              poses=poses,groups={k:[x["id"] for x in v] for k,v in groups.items()})
    (out/"pose.json").write_text(json.dumps(data,indent=2,allow_nan=False))


if __name__=="__main__":
    run()
