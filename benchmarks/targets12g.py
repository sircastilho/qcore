"""Transfer entry shares to a distribution over exact minimum-hop target sets."""
from pathlib import Path
import hashlib
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT=Path("results/task_12G")
J=Path("results/task_11J")
SHAPES=("flat","sphere","cone","rounded")


def verified(path,digests):
    raw=path.read_bytes()
    if hashlib.sha256(raw).hexdigest()!=digests[str(path)]:
        raise ValueError(f"Source mismatch: {path}")
    return json.loads(raw)


def project(shares,hops):
    """Return mask masses, unreachable marginal masses and conditional mean hops."""
    p=np.asarray(shares,float)
    h=np.asarray(hops,float)
    if (p.ndim!=2 or h.shape!=(len(p),4) or not np.isfinite(p).all() or
        np.any(p<0) or not np.allclose(p.sum(0),1,rtol=0,atol=1e-12)):
        raise ValueError("Invalid entry distribution or dimensions")
    live=np.isfinite(h)
    if np.isinf(h).any() or np.any(h[live]<0) or np.any(h[live]%1):
        raise ValueError("Require integer hops or missing values")
    best=np.where(live,h,np.inf).min(axis=1,keepdims=True)
    bits=(h==best)@np.array([1,2,4,8])
    mass=np.array([np.bincount(bits,weights=v,minlength=16) for v in p.T])
    reachable=p.T@live
    mean=np.divide(p.T@np.where(live,h,0),reachable,where=reachable>0,out=np.full_like(reachable,np.nan))
    return mass,p.T@(~live),mean


def run():
    OUT.mkdir(exist_ok=True,parents=True)
    digests=json.loads((J/"manifest.json").read_text())["files"]
    graph=verified(Path("results/task_11G/maps.json"),digests)
    probe=verified(Path("results/task_11H/probe.json"),digests)
    assert all(graph["info"][k]==probe["info"][k] for k in ("sha256","rows","altloc"))
    routes=graph["routes"]
    centers=graph["centers"]
    assert centers==["CU601","CU602","CU603","CU604"]
    beta0=json.loads(Path("results/task_11I/shares.json").read_text())
    table={}
    for mode in ("allowed","barred"):
        table[mode]={s:[routes[mode][c][s]["hops"] for c in centers] for s in probe["info"]["labels"]}
    assert table["allowed"]==table["barred"]
    fig,axes=plt.subplots(2,4,figsize=(10,5),layout="constrained")
    result={}
    for k,shape in enumerate(SHAPES):
        data=verified(J/(shape+"-shares.json"),digests)
        masses=np.full((4,81,81,16),np.nan)
        missing=np.full((4,81,81,4),np.nan)
        means=np.full_like(missing,np.nan)
        for pos,weights in data.items():
            y,x=map(int,pos.split(","))
            base=beta0[pos+",0"]
            assert base.keys()==weights.keys() and 0<=y<=80 and 0<=x<=80
            p=[[base[s],*weights[s]] for s in weights]
            h=[table["allowed"][s] for s in weights]
            masses[:,y,x],missing[:,y,x],means[:,y,x]=project(p,h)
        mask=np.isfinite(masses[0,:,:,0])
        assert mask.sum()==3871 and not np.any(missing[:,mask])
        if k==0:
            ref=masses[0]
            reference_mask=mask
        else:
            np.testing.assert_array_equal(reference_mask,mask)
            np.testing.assert_allclose(ref,masses[0],rtol=0,atol=1e-13)
        np.savez_compressed(OUT/(shape+".npz"),mass=masses,unreachable=missing,conditional_hops=means)
        v=np.abs(np.diff(masses,axis=0)).sum(axis=-1)/2
        ties=masses[..., [i for i in range(16) if i.bit_count()>1]].sum(-1)
        result[shape]=dict(mean_tv=np.nanmean(v,axis=(1,2)).tolist(),above005=(v>.05).sum((1,2)).tolist(),
                           mean_tied_mass=np.nanmean(ties,axis=(1,2)).tolist())
        print(shape,result[shape])
        for r in (0,1):
            ax=axes[r,k]
            im=ax.imshow(v[r+1],origin="lower",extent=(-4.05,4.05,-4.05,4.05),vmin=0,vmax=.1,cmap="magma",interpolation="nearest")
            ax.set_facecolor("#ededed")
            if r==0:
                ax.set_title(shape.capitalize())
            if k==0:
                ax.set_ylabel(["Metric","Lift"][r])
    fig.colorbar(im,ax=axes,label="Target-set total variation",extend="max")
    folder=Path("figures/task_12G")
    folder.mkdir(exist_ok=True,parents=True)
    for ext in ("pdf","svg"):
        fig.savefig(folder/f"targets.{ext}")
    plt.close(fig)
    result["source_sha256"]={**digests,"results/task_11I/shares.json":hashlib.sha256(Path("results/task_11I/shares.json").read_bytes()).hexdigest()}
    (OUT/"summary.json").write_text(json.dumps(result,indent=2))


if __name__=="__main__":
    run()
