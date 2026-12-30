"""Projected upper-envelope area under a flat disk, synthetic 6IQZ controls."""
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from Bio.PDB.SASA import ATOMIC_RADII
from qcore_identity import residue_key
from qcore_workflow import selection, coordinates
from benchmarks.conformations12d import PDB

R = .35
GAP = .10


def sample(xyz, radii, labels, center, n):
    xy = xyz[:, :2] - center
    offset = np.maximum(np.linalg.norm(xy,axis=1)-R,0.)
    eligible = offset <= radii
    apex = np.full(len(xyz),-np.inf)
    apex[eligible] = xyz[eligible,2]+np.sqrt(radii[eligible]**2-offset[eligible]**2)
    height = float(apex.max())
    assert np.isfinite(height)
    pitch = 2*R/n
    axis = (np.arange(n)+.5-n/2)*pitch
    x,y = np.meshgrid(axis,axis)
    disk = x*x+y*y <= R**2
    x,y = x[disk],y[disk]
    h = np.full(len(x),-np.inf)
    owner = np.full(len(x),-1)
    for i in np.flatnonzero(apex>=height-GAP):
        d = radii[i]**2-(x-xy[i,0])**2-(y-xy[i,1])**2
        ids = np.flatnonzero(d>=0)
        z = xyz[i,2]+np.sqrt(d[ids])
        higher = z>h[ids]
        h[ids[higher]] = z[higher]
        owner[ids[higher]] = i
    valid = h>=height-GAP
    assert valid.any() and h.max()<=height+1e-12 and np.all(owner[valid]>=0)
    names,counts = np.unique(labels[owner[valid]],return_counts=True)
    weights = counts/counts.sum()
    return dict(pitch_nm=pitch,center_nm=center,height_nm=height,area_nm2=float(counts.sum()*pitch**2),
                fraction=dict(zip(names.tolist(),weights.tolist())),effective=float(1/(weights@weights)))


def run():
    atoms,info=selection(PDB,scope="protein-metals")
    assert info["sha256"]=="bcb739d4124313fc95b68163e91b044ef8089352d53f95ed5d4a1a90edd8790a" and len(atoms)==4257
    pivot=coordinates(atoms).mean(0)
    atoms=[a for a in atoms if a.component_class=="standard_amino_acid"]
    xyz=coordinates(atoms)-pivot
    labels=np.array([a.residuo+str(a.author_sequence) for a in atoms])
    assert len(set(labels))==len(set(map(residue_key,atoms)))==535
    assert all(a.tipo_atomo.upper() in ATOMIC_RADII for a in atoms)
    radii=np.array([ATOMIC_RADII[a.tipo_atomo.upper()]/10 for a in atoms])
    cases=[]
    for center in [(0,0),(.5,0),(0,.5),(-.5,0),(0,-.5),(1,1),(-1,-1)]:
        rows=[sample(xyz,radii,labels,center,n) for n in [14,35,70,140,280,560]]
        cases.append(rows)
        print(rows[-1],rows[-2]["effective"])
    data=dict(info=info,pivot_nm=pivot.tolist(),radius_nm=R,gap_nm=GAP,cases=cases)
    out=Path("results/task_11H")
    out.mkdir(exist_ok=True,parents=True)
    (out/"area.json").write_text(json.dumps(data,allow_nan=False))
    fig,ax=plt.subplots(figsize=(8,3.3),layout="constrained")
    for rows in cases:
        ax.plot([r["pitch_nm"]*1000 for r in rows],[r["effective"] for r in rows],".-",label=str(rows[0]["center_nm"]))
    ax.set(xscale="log",xlabel="Lateral pitch (pm)",ylabel="Effective residue count",xticks=[1.25,2.5,5,10,20,50],xticklabels=["1.25","2.5","5","10","20","50"])
    ax.minorticks_off()
    ax.legend(title="Disk center (nm)",bbox_to_anchor=(1,1),loc="upper left",frameon=False)
    out=Path("figures/task_11H")
    out.mkdir(exist_ok=True,parents=True)
    fig.savefig(out/"area.pdf")
    plt.close(fig)


if __name__=="__main__":
    run()
