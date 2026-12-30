"""Compare metrics on the same visible projected samples, with common beta."""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from benchmarks.weights11i import fractions, raster, molecule, profile, PRIOR
from benchmarks.shaft11j import solid_clearance
from benchmarks.distance11i import clearance

OUT=Path("results/task_11J")
FIG=Path("figures/task_11J")


def run():
    xyz,a,owner,info=molecule()
    surface,labels=raster(xyz,a,owner)
    h=np.load(PRIOR/"probe.npz")
    specs=json.loads((PRIOR/"probe.json").read_text())
    assert info["protein_rows"]==specs["info"]["protein_rows"]
    y,x=np.mgrid[-35:35,-35:35]
    keep=(2*x+1)**2+(2*y+1)**2<=70**2
    y,x=y[keep],x[keep]
    rho=np.hypot(x+.5,y+.5)*.01
    results=[]
    fig,axes=plt.subplots(2,4,figsize=(10,5.2),layout="constrained")
    for k,row in enumerate(specs["rows"][:4]):
        tip=row["kind"]
        assert tip==("flat","sphere","cone","rounded")[k]
        assert row["radius"]==.35 and row["angle"]==30
        rise=profile(rho,tip,.35,30)
        top=h[f"h{k}"]
        diff=np.full((2,81,81),np.nan)
        shares={}
        log_area=np.full((4,81,81),np.nan)
        for i,j in zip(*np.nonzero(top)):
            s=(40+i*10+y,40+j*10+x)
            ids=labels[s]
            ok=ids>=0
            if not ok.any():
                continue
            z=surface[s][ok]-top[i,j]
            p,s0=fractions(ids[ok],rise[ok]-z,10.)
            dist=solid_clearance if k<2 else clearance
            first=dist(rho[ok],z,0.,tip)
            second=dist(rho[ok],z-.1,0.,tip)
            assert np.all(second>=first-1e-12)
            q,s1=fractions(ids[ok],first,10.)
            t,s2=fractions(ids[ok],second,10.)
            shares[f"{i},{j}"]={info["labels"][v]:[float(p[v]),float(q[v]),float(t[v])]
                                  for v in np.unique(ids[ok])}
            log_area[:,i,j]=np.log(.01**2)+np.array([s0,s0-1.,s1,s2])
            assert s2<=s1+1e-12
            diff[:,i,j]=[abs(p-q).sum()/2,abs(q-t).sum()/2]
        (OUT/(tip+"-shares.json")).write_text(json.dumps(shares,allow_nan=False))
        np.save(OUT/(tip+"-log-area.npy"),log_area)
        if k==0:
            np.testing.assert_allclose(log_area[:2],log_area[2:],atol=1e-12,rtol=0)
            assert np.nanmax(diff)<1e-12
        for l in range(2):
            ax=axes[l,k]
            im=ax.imshow(diff[l],origin="lower",extent=(-4.05,4.05,-4.05,4.05),vmin=0,vmax=.12,cmap="magma")
            ax.set_facecolor("#dddddd")
            ax.set_xticks([-3,0,3])
            ax.set_yticks([-3,0,3])
            if not l:
                ax.set_title(tip.capitalize())
            if not k:
                ax.set_ylabel(["Metric change","Lift change"][l])
        np.save(OUT/(tip+".npy"),diff)
        entry=dict(tip=tip,n=int(np.isfinite(diff[0]).sum()),mean=np.nanmean(diff,axis=(1,2)).tolist(),
                   maximum=np.nanmax(diff,axis=(1,2)).tolist(),above_005=(diff>.05).sum((1,2)).tolist())
        print(entry,flush=True)
        results.append(entry)
    fig.colorbar(im,ax=axes,label="Total variation",extend="max")
    FIG.mkdir(parents=True,exist_ok=True)
    for ext in ("pdf","svg"):
        fig.savefig(FIG/f"compare.{ext}")
    (OUT/"comparison.json").write_text(json.dumps(results,indent=2))
    plt.close(fig)


if __name__=="__main__":
    OUT.mkdir(parents=True,exist_ok=True)
    run()
