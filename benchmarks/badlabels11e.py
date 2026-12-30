"""Fixed rotation banks, identical shifts, explicit nuisance mask and synthetic anchors."""
from pathlib import Path
import json
import numpy as np
from scipy.spatial.transform import Rotation
from benchmarks.stress11c import XYZ, ROT, RC, raster, make_map, error
from qcore_landmarks import search_partial
from qcore_orientation import threshold_mask


def run():
    out=Path("results/task_11E")
    fig=Path("figures/task_11E")
    for d in (out,fig):
        d.mkdir(parents=True,exist_ok=True)
    clean=raster(XYZ,ROT[1]).astype(float)
    noisy=np.random.default_rng(11481).normal(clean,.32)
    source=make_map(noisy)
    origin=source.xy(RC)*.1
    ids=[0,1,2,3]
    points=(XYZ-XYZ.mean(0))[ids]@ROT[1,:2].T+origin
    anchors=dict(indices=ids,xy_nm=points+np.random.default_rng(171).normal(0,.02,points.shape),
                 provenance="Synthetic second measurement, full-field labels, Gaussian 0.02 nm per axis")
    from itertools import combinations
    labels=anchors["xy_nm"]
    scenarios={"Free":None,"Correct":labels,"Bias":labels+[.30,0.]}
    for i,j in combinations(ids,2):
        swapped=labels.copy()
        swapped[[i,j]]=labels[[j,i]]
        scenarios[f"{i}↔{j}"]=swapped
    target=threshold_mask(source.values,.5)
    roi=np.ones_like(target)
    roi[:,:24]=False
    runs=[]
    for seed in (11,12,13):
        bank=np.concatenate((np.eye(3)[None],Rotation.random(1023,random_state=seed).as_matrix()))
        assert not any(np.allclose(r,ROT[1]) for r in bank)
        for name,locations in scenarios.items():
            kwargs={}
            if locations is not None:
                record=dict(anchors,xy_nm=locations,provenance=anchors["provenance"]+" / "+name)
                kwargs=dict(anchors=record,rms_nm=.20)
            result=search_partial(source,XYZ,target=target,roi=roi,rotations=bank,
                                  min_coverage=.5,tolerance=.05,**kwargs)
            result.pop("rotations")
            for pose in result["poses"]:
                pose.update(error(pose,origin))
                if locations is not None:
                    projected=(XYZ-XYZ.mean(0))[ids]@np.array(pose["rotation"])[:2].T+pose["center_xy_nm"]
                    residual=np.linalg.norm(projected-locations,axis=1)
                    pose["residual_nm"]=residual.tolist()
                    assert np.isclose(np.sqrt(np.mean(residual**2)),pose["anchor_rms_nm"],atol=1e-12,rtol=0)
            runs.append(dict(method=name,seed=seed,**result))
            best=(result["poses"] or [{}])[0]
            print(seed,name,len(result["poses"]),best.get("angle_deg"),best.get("probe_nm"),flush=True)
    (out/"badlabels.json").write_text(json.dumps(runs,allow_nan=False))
    plot(fig,runs,list(scenarios))


def plot(fig,runs,names):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    f,axes=plt.subplots(2,1,figsize=(8,4),layout="constrained",sharex=True)
    for ax,key,title in zip(axes,["angle_deg","probe_nm"],["Rotation error (°)","Held-out site error (nm)"]):
        for row in runs:
            i=names.index(row["method"])
            x=i+(row["seed"]-12)*.18
            y=[p[key] for p in row["poses"]]
            color=["#546879","#00776f","#bc5417"][min(i,2)]
            if y:
                ax.vlines(x,min(y),max(y),color=color,alpha=.6)
                ax.scatter(x,y[0],color=color,s=16)
            else:
                ax.scatter(x,.5,transform=ax.get_xaxis_transform(),marker="x",color="gray",s=16)
        ax.set_xticks(range(len(names)),names)
        ax.set_xlim(-.5,len(names)-.5)
        ax.set_title(title,loc="left",fontsize=11)
        ax.set_ylim(bottom=0)
        ax.spines[["top","right"]].set_visible(False)
    f.savefig(fig/"badlabels.pdf")


if __name__=="__main__":
    run()
