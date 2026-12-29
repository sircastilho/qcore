"""Synthetic held-out pose stress test. No measured map or physical probe."""
from pathlib import Path
import json
import numpy as np
from benchmarks.validation11 import XYZ, ROT, RC, raster, make_map
from qcore_orientation import search

PROBE = np.array([.18, -.12, .35])  # nm from centroid


def error(pose, origin):
    r = np.asarray(pose["rotation"])
    cos = (np.trace(r @ ROT[1].T)-1)/2
    delta = pose["center_xy_nm"] - origin + ((r-ROT[1]) @ PROBE)[:2]
    return dict(angle_deg=float(np.rad2deg(np.arccos(np.clip(cos,-1,1)))),
                probe_nm=float(np.linalg.norm(delta)))


def trial(source, seed, clip, samples=1024):
    roi = np.ones(source.values.shape, bool)
    if clip:
        roi[:, :24] = False
    fit = search(source, XYZ, threshold=.5, samples=samples, seed=seed,
                 refine=True, tolerance=.05, roi=roi)
    assert not any(np.allclose(r,ROT[1],rtol=0,atol=1e-10) for r in fit["rotations"])
    origin = source.xy(RC)*.1
    poses = [dict(**error(p, origin), iou=p["iou"], rc=p["center_rc"],
                  rotation=p["rotation"]) for p in fit["poses"]]
    return dict(seed=seed,visibility=fit["visibility"],spread=fit["spread"],active=fit["active_pixels"],poses=poses)


def run():
    Path("results/task_11C").mkdir(parents=True,exist_ok=True)
    Path("figures/task_11C").mkdir(parents=True,exist_ok=True)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    clean = raster(XYZ, ROT[1]).astype(float)
    noisy = np.random.default_rng(11481).normal(clean,.32)
    data = {}
    for label,image,clip in [("Clean",clean,False),("Noise",noisy,False),
                             ("Crop",clean,True),("Both",noisy,True)]:
        data[label]=[trial(make_map(image),seed,clip) for seed in (11,12,13)]
    Path("results/task_11C/stress.json").write_text(json.dumps(dict(
        probe_nm=PROBE.tolist(),truth=ROT[1].tolist(),rc=RC.tolist(),
        samples=1024,tolerance=.05,noise_seed=11481,sigma=.32,
        first_kept_column=24,cases=data),indent=2))
    fig,axes=plt.subplots(1,2,figsize=(9,3),layout="constrained")
    for ax,key,title in zip(axes,["angle_deg","probe_nm"],
                            ["A   Rotation error (°)","B   Hidden site error (nm)"]):
        for i,(label,group) in enumerate(data.items()):
            for j,item in enumerate(group):
                values=[p[key] for p in item["poses"]]
                x=i+.19*(j-1)
                ax.vlines(x,min(values),max(values),color="#137e80",lw=3)
                ax.scatter(x,values[0],color="#c95416",s=21,zorder=3)
                if key=="angle_deg":
                    p=item["poses"][0]
                    print(label,item["seed"],item["active"],len(values),
                          *[round(v,3) for v in (p["iou"],min(values),values[0],max(values),p["probe_nm"])])
        ax.set_xticks(range(4),list(data))
        ax.set_title(title,loc="left",weight="bold",fontsize=11)
        ax.set_ylim(bottom=0)
        ax.spines[["top","right"]].set_visible(False)
    fig.savefig("figures/task_11C/stress.pdf")


if __name__=="__main__":
    run()
