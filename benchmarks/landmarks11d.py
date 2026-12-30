"""Fixed rotation banks, identical shifts, explicit nuisance mask and synthetic anchors."""
from pathlib import Path
import json
import numpy as np
from scipy.spatial.transform import Rotation
from benchmarks.stress11c import XYZ, ROT, RC, raster, make_map, error
from qcore_landmarks import search_partial
from qcore_orientation import threshold_mask


def run():
    out=Path("results/task_11D")
    fig=Path("figures/task_11D")
    for d in (out,fig):
        d.mkdir(parents=True,exist_ok=True)
    clean=raster(XYZ,ROT[1]).astype(float)
    noisy=np.random.default_rng(11481).normal(clean,.32)
    sources=[make_map(x) for x in (clean,noisy)]
    origin=sources[0].xy(RC)*.1
    ids=[0,1,2,3]
    points=(XYZ-XYZ.mean(0))[ids]@ROT[1,:2].T+origin
    anchors=dict(indices=ids,xy_nm=points+np.random.default_rng(171).normal(0,.02,points.shape),
                 provenance="Synthetic second measurement, full-field labels, Gaussian 0.02 nm per axis")
    runs=[]
    for seed in (11,12,13):
        bank=np.concatenate((np.eye(3)[None],Rotation.random(1023,random_state=seed).as_matrix()))
        assert not any(np.allclose(r,ROT[1]) for r in bank)
        for case,source in zip(("Crop","Crop + noise"),sources):
            target=threshold_mask(source.values,.5)
            roi=np.ones_like(target)
            roi[:,:24]=False
            for name in ("Full","Visible","Anchored"):
                kwargs=dict(anchors=anchors,rms_nm=.20) if name=="Anchored" else {}
                result=search_partial(source,XYZ,target=target,roi=roi,rotations=bank,
                                      min_coverage=.5,full=name=="Full",**kwargs)
                result.pop("rotations")
                for pose in result["poses"]:
                    pose.update(error(pose,origin))
                runs.append(dict(case=case,method=name,seed=seed,**result))
                best=(result["poses"] or [{}])[0]
                print(case,seed,name,len(result["poses"]),best.get("angle_deg"),best.get("probe_nm"),flush=True)
    (out/"landmarks.json").write_text(json.dumps(runs,allow_nan=False))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    f,axes=plt.subplots(1,2,figsize=(9,3.4),layout='constrained')
    for ax,key,title in zip(axes,['angle_deg','probe_nm'],['A    Rotation error (°)','B    Held-out site error (nm)']):
        for j,case in enumerate(("Crop","Crop + noise")):
            for i,name in enumerate(("Full","Visible","Anchored")):
                for row in runs:
                    if row["method"]!=name or row["case"]!=case or not row["poses"]:
                        continue
                    x=i+(j-.5)*.38+(row["seed"]-12)*.075
                    y=[p[key] for p in row["poses"]]
                    color=["#146490","#b34e15"][j]
                    ax.vlines(x,min(y),max(y),color=color,alpha=.5)
                    ax.scatter(x,y[0],color=color,label=case if i==0 and row["seed"]==11 else None)
        ax.set_xticks(range(3),["Full","Visible","Anchored"])
        ax.set_title(title,loc="left")
        ax.set_ylim(bottom=0)
        ax.spines[["top","right"]].set_visible(False)
    axes[1].legend(loc="upper right",fontsize=8)
    f.savefig(fig/"landmarks.pdf")


if __name__=="__main__":
    run()
