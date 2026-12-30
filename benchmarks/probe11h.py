"""Structural contact envelope above a hypothetical support plane. Units nm."""
from pathlib import Path
import json
import numpy as np
from scipy.spatial import cKDTree
from Bio.PDB.SASA import ATOMIC_RADII
from benchmarks.maps11g import selection, PDB, coordinates
from qcore_identity import residue_key
from benchmarks.tip11h import contact

OUT=Path("results/task_11H")
FIG=Path("figures/task_11H")
SHAPES=[("flat",.35,30),("sphere",.35,30),("cone",.35,30),("rounded",.35,30),
        ("sphere",.7,30),("sphere",1.4,30),("rounded",.15,30),("rounded",.7,30),
        ("cone",.35,45),("rounded",.35,45)]


def molecule():
    atoms,info=selection(PDB,scope="protein-metals")
    assert info["sha256"]=="bcb739d4124313fc95b68163e91b044ef8089352d53f95ed5d4a1a90edd8790a"
    pivot=coordinates(atoms).mean(0)
    aa=[a for a in atoms if a.component_class=="standard_amino_acid"]
    xyz=coordinates(aa)-pivot
    radii=np.array([ATOMIC_RADII[a.tipo_atomo]/10 for a in aa])
    z0=min(xyz[:,2]-radii)
    xyz[:,2]-=z0
    ids={}
    owner=np.array([ids.setdefault(residue_key(a),len(ids)) for a in aa])
    info.update(pivot_nm=pivot.tolist(),support_relative_nm=z0,protein_rows=[a.source_row for a in aa],
                residue_keys=[list(k) if isinstance(k,tuple) else vars(k) for k in ids],
                labels=[k.component+str(k.author_sequence) for k in ids])
    return xyz,radii,owner,info


def envelope(xyz,radii,owner,grid,kind,radius,angle):
    finite=kind in ("flat","sphere")
    points=grid.reshape(-1,2)
    if finite:
        ids=cKDTree(xyz[:,:2]).query_ball_point(points,radius+max(radii),p=np.inf,return_sorted=True)
    all_ids=np.arange(len(xyz))
    heights=np.zeros(len(points))
    first=np.full(len(points),-1)
    ties={}
    for j,p in enumerate(points):
        idx=np.asarray(ids[j],dtype=int) if finite else all_ids
        if not len(idx):
            continue
        delta=xyz[idx,:2]-p
        rho=np.hypot(delta[:,0],delta[:,1])
        z=xyz[idx,2]+contact(rho,radii[idx],kind,radius=radius,angle=angle)
        h=max(0.,z.max())
        heights[j]=h
        if h>0:
            winners=np.unique(owner[idx[z==h]])
            first[j]=winners[0]
            if len(winners)>1:
                ties[j]=winners.tolist()
    return heights.reshape(grid.shape[:2]),first.reshape(grid.shape[:2]),ties


def lattice(n):
    a=np.arange(-n,n+1)*4/n
    return np.stack(np.meshgrid(a,a),axis=-1)


def run():
    OUT.mkdir(parents=True,exist_ok=True)
    xyz,radii,owner,info=molecule()
    grid=lattice(40)
    maps={}
    rows=[]
    for i,(kind,r,theta) in enumerate(SHAPES):
        h,entry,ties=envelope(xyz,radii,owner,grid,kind,r,theta)
        maps[f"h{i}"],maps[f"entry{i}"]=h,entry
        both=(entry>=0)&(maps["entry0"]>=0)
        row=dict(kind=kind,radius=r,angle=theta,active=int((entry>=0).sum()),center=info["labels"][entry[40,40]],
                 common=int(both.sum()),changed=int(((entry!=maps["entry0"])&both).sum()),
                 center_nm=float(h[40,40]),peak_nm=float(h.max()),ties=ties)
        rows.append(row)
        print(i,str(row)[:180],flush=True)
    assert np.all(maps["h3"]>=maps["h1"]-1e-12)
    assert np.all(maps["h5"]>=maps["h4"]-1e-12) and np.all(maps["h4"]>=maps["h1"]-1e-12)
    # A single fine scan gives exactly nested pitch comparisons.
    fine,entry,ties=envelope(xyz,radii,owner,lattice(80),"flat",.35,30)
    np.testing.assert_array_equal(fine[::2,::2],maps["h0"])
    maps.update(fine=fine,fine_entry=entry)
    sampling=[]
    for step in (1,2,4,8):
        h=fine[::step,::step]
        index=np.minimum((np.arange(len(fine)) + step//2)//step,len(h)-1)
        reconstructed=h[np.ix_(index,index)]
        sampling.append(dict(pitch=.05*step,width=len(h),peak=float(h.max()),
                             mae=float(np.abs(reconstructed-fine).mean()),
                             support_changed=int(((reconstructed>0)!=(fine>0)).sum())))
    print(sampling)
    np.savez_compressed(OUT/"probe.npz",**maps)
    (OUT/"probe.json").write_text(json.dumps(dict(info=info,rows=rows,sampling=sampling,fine_ties=ties),allow_nan=False))


if __name__=="__main__":
    run()
