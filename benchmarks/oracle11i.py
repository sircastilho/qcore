"""Projected upper-envelope area under a flat disk, synthetic 6IQZ controls."""
import json
from pathlib import Path
from math import fsum, exp
import numpy as np
from Bio.PDB.SASA import ATOMIC_RADII
from qcore_identity import residue_key
from qcore_workflow import selection, coordinates
from benchmarks.conformations12d import PDB

R = .35

def sample(xyz,radii,labels,center):
    xy = xyz[:, :2]-center
    rmin = np.maximum(0,np.hypot(*xy.T)-R)
    ids = np.flatnonzero(rmin<=radii)
    height = max(xyz[i,2]+np.sqrt(radii[i]**2-rmin[i]**2) for i in ids)
    x,y = np.meshgrid(np.arange(-69,70,2),np.arange(-69,70,2))
    mask = x*x+y*y<=70**2
    points = np.column_stack((x[mask],y[mask]))/200
    d = radii[ids]**2 - ((points[:,None]-xy[ids])**2).sum(axis=2)
    z = xyz[ids,2] + np.sqrt(np.maximum(d,0))
    z[d<0]=-np.inf
    z = z[np.isfinite(z).any(axis=1)]
    gap = height-z.max(axis=1)
    assert gap.min()>=-1e-12
    owners=labels[ids[z.argmax(axis=1)]]
    for beta in (0,5,10,20):
        weights={str(name):fsum(exp(-beta*g) for g in gap[owners==name]) for name in np.unique(owners)}
        total=fsum(weights.values())
        p={k:v/total for k,v in weights.items()}
        assert abs(fsum(p.values())-1)<1e-14
        yield dict(center_nm=list(center),beta=beta,fraction=p,
                   weighted_area_nm2=total*.01**2,effective=1/fsum(v*v for v in p.values()))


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
        cases.extend(sample(xyz,radii,labels,center))
    return dict(sha256=info["sha256"],pitch_nm=.01,radius_nm=R,cases=cases)


if __name__=="__main__":
    out=Path("results/task_11I/oracle.json")
    out.parent.mkdir(parents=True,exist_ok=True)
    data=run()
    out.write_text(json.dumps(data,indent=2,allow_nan=False))
    print([(r["center_nm"],r["beta"],round(r["effective"],4)) for r in data["cases"][:12]])
