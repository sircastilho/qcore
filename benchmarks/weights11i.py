"""Synthetic projected geometric weighting, no calibration or electronic transport."""
from pathlib import Path
import json
import numpy as np
from benchmarks.probe11h import molecule,OUT as PRIOR
from benchmarks.visible11h import raster
from benchmarks.curved11h import profile

OUT=Path("results/task_11I")
BETAS=(0,5,10,20)
RADII=(.15,.25,.35)


def fractions(ids,d,beta):
    """Normalized shares and log of unscaled sum, stabilized at the closest sample."""
    if not np.isfinite(beta) or beta<0 or not len(d) or not np.isfinite(d).all() or d.min() < -1e-12:
        raise ValueError("Expected finite nonnegative decay and resolved geometric clearances")
    if ids.shape!=d.shape or ids.dtype.kind not in "iu" or ids.min()<0:
        raise ValueError("Invalid residue assignment")
    minimum=d.min()
    weights=np.bincount(ids,weights=np.exp(-beta*(d-minimum)))
    total=weights.sum()
    return weights/total,float(np.log(total)-beta*minimum)


def run():
    OUT.mkdir(parents=True,exist_ok=True)
    xyz,a,owner,info=molecule()
    source=json.loads((PRIOR/"probe.json").read_text())
    assert info["protein_rows"]==source["info"]["protein_rows"]
    h=np.load(PRIOR/"probe.npz")
    surface,labels=raster(xyz,a,owner)
    o=np.arange(-35,35)
    y,x=np.meshgrid(o,o,indexing="ij")
    shape=(4,3,4,81,81)
    eff=np.full(shape,np.nan)
    log_area=np.full(shape,np.nan)
    dominant=np.full(shape,-1,dtype=np.int16)
    tied=np.zeros(shape,dtype=bool)
    gate=np.full((4,3,81,81),np.nan)
    records={}
    for k,spec in enumerate(source["rows"][:4]):
        height=h[f"h{k}"]
        for j,r in enumerate(RADII):
            valid=(2*y+1)**2+(2*x+1)**2<=round(200*r)**2
            dy,dx=y[valid],x[valid]
            u=np.hypot(dx+.5,dy+.5)*.01
            g=profile(u,spec["kind"],spec["radius"],spec["angle"])
            for v,w in zip(*np.nonzero(height)):
                s=(dy+40+10*v,dx+40+10*w)
                b=labels[s]
                mask=b>=0
                if not mask.any():
                    continue
                d=(height[v,w]+g-surface[s])[mask]
                ids=b[mask]
                near=d<=.10
                if near.any():
                    gated=np.bincount(ids[near])
                    gate[k,j,v,w]=gated.sum()**2/(gated@gated)
                for l,beta in enumerate(BETAS):
                    weights,logsum=fractions(ids,d,beta)
                    key=k,j,l,v,w
                    eff[key]=1/(weights@weights)
                    log_area[key]=logsum+np.log(.01**2)
                    leaders=np.flatnonzero(weights==weights.max())
                    if len(leaders)==1:
                        dominant[key]=leaders[0]
                    else:
                        tied[key]=True
                    if k==0 and j==2:
                        records[f"{v},{w},{beta}"]={info["labels"][i]:float(weights[i]) for i in np.flatnonzero(weights)}
            print(spec["kind"],r,int(np.isfinite(eff[k,j,0]).sum()),flush=True)
    baseline=np.load(PRIOR/"visible.npz")["eff_0"]
    np.testing.assert_allclose(gate[0,2],baseline,atol=1e-12,rtol=0)
    np.savez_compressed(OUT/"maps.npz",eff=eff,log_area=log_area,dominant=dominant,tied=tied,gate=gate)
    (OUT/"shares.json").write_text(json.dumps(records,allow_nan=False))
    summary=[]
    common=np.isfinite(eff[:,:,0]).all(axis=(0,1))
    for k in range(4):
        for j,r in enumerate(RADII):
            e=eff[k,j][:,common]
            first=dominant[k,j,0]
            last=dominant[k,j,-1]
            valid=common&(first>=0)&(last>=0)
            summary.append(dict(kind=source["rows"][k]["kind"],r=r,mean=e.mean(1).tolist(),
                                higher=int((e[-1]>e[0]+1e-10).sum()),
                                changed=int(((first!=last)&valid).sum()),paired=int(valid.sum())))
    metadata=dict(beta=BETAS,radius=RADII,labels=info["labels"],common=int(common.sum()),summary=summary)
    (OUT/"summary.json").write_text(json.dumps(metadata,indent=2))
    print(metadata["common"],summary[2])


if __name__=="__main__":
    run()
