"""Finite synthetic comparisons for D-006, with no experimental fitting interface."""
from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from benchmarks.task_04_pose import Pose, project

ROOT=Path(__file__).resolve().parents[1]
SITES=np.array([[-3,-2,0],[3,-1,0],[2,3,0],[-2,1,0],[.4,-.7,0]],float)
ANGLES=[(x,0,z) for x in (-60,-30,0,30,60) for z in range(0,360,15)]


def image(xyz, step):
    """Pixel centers inside the union of projected disks, on a fixed 12 Å field."""
    axis=np.arange(-6+step/2,6,step)
    x,y=np.meshgrid(axis,axis)
    return np.logical_or.reduce([(x-u)**2+(y-v)**2<=.8**2 for u,v in xyz])


def experiment():
    cloud=np.vstack([SITES,[0,0,2]])
    poses=[Pose(a).forward(cloud) for a in ANGLES]
    target=poses[ANGLES.index((30,0,45))]
    projected=np.array([project(x[:-1]) for x in poses])
    obs=project(target[:-1])
    values=[]
    rng=np.random.default_rng(5005)
    for noise in (0,.1,.5,1.):
        for scale in (.9,1.,1.1):
            jitter=rng.standard_normal((100,len(obs),2))*noise
            measurements=obs*scale+jitter
            err=np.sqrt(np.sum((projected[None]-measurements[:,None])**2,axis=-1).mean(axis=-1))
            best=err.min(axis=1)
            tied=np.abs(err-best[:,None])<=1e-10
            values.append({"noise_A":noise,"scale":scale,
                           "truth_in_best_of_100":int(tied[:,ANGLES.index((30,0,45))].sum()),
                           "median_min_rms_A":float(np.median(best)),
                           "nonunique_of_100":int((tied.sum(axis=1)>1).sum())})
    masks=[]
    for step in (.125,.5,1.,2.):
        ref=image(obs,step)
        scores=[]
        for candidate in projected:
            m=image(candidate,step)
            scores.append(int((ref&m).sum())/int((ref|m).sum()))
        masks.append({"pitch_A":step,"perfect_matches":[a for a,s in zip(ANGLES,scores) if s==1],
                      "within_0.1_of_best":sum(s>=.9 for s in scores),"scores":scores})
    heights=[float(np.sqrt(np.mean((xyz[:-1,2]-target[:-1,2])**2))) for xyz in poses]
    return {"seed":5005,"planar_sites_A":SITES.tolist(),"hidden_A":cloud[-1].tolist(),
            "truth":[30,0,45],"angles":ANGLES,"visible_xy_A":obs.tolist(),
            "hidden_xy_A":[project(poses[ANGLES.index((x,0,45))][-1]).tolist() for x in (-30,30)],
            "sensitivity":values,"masks":masks,"signed_height_rms_A":heights}


def run():
    data=experiment()
    (ROOT/"results/task_05_controls.json").write_text(json.dumps(data,indent=2)+"\n")
    fig,(a,b)=plt.subplots(1,2,figsize=(9,3.5),layout="constrained")
    x,y=np.transpose(data["visible_xy_A"])
    for i,j in zip(x,y):
        a.add_patch(plt.Circle((i,j),.8,color="#95b5cc",alpha=.7))
    for p,col,label in zip(data["hidden_xy_A"],["#bf5523","#17656e"],["−30°","+30°"]):
        a.scatter(*p,c=col,s=55,label=label)
    a.set(aspect="equal",xlim=(-5,5),ylim=(-5,5),xlabel="x (Å)",ylabel="y (Å)",title="Same visible sites, different marker")
    a.legend(fontsize=8,loc="lower right")
    for scale,col in zip((.9,1.,1.1),("#bf5523","#17656e","#485996")):
        rows=[row for row in data["sensitivity"] if row["scale"]==scale]
        b.plot([r["noise_A"] for r in rows],[r["truth_in_best_of_100"] for r in rows],"o-",color=col,label=f"Scale {scale:.1f}")
    b.set(xlabel="Noise per axis (Å, standard deviation)",ylabel="Trials retaining truth (%)",ylim=(0,105),title="Retention includes ambiguous ties")
    b.legend(fontsize=8)
    fig.suptitle("Synthetic controls   /   planted tilt +30° and in-plane angle 45°")
    folder=ROOT/"figures/task_05"
    folder.mkdir(exist_ok=True)
    for ext in ("svg","pdf"):
        fig.savefig(folder/f"ambiguity.{ext}")
    plt.close(fig)
    return data


if __name__=="__main__":
    d=run()
    print(d["hidden_xy_A"],d["sensitivity"])
    print([(r["pitch_A"],len(r["perfect_matches"]),r["within_0.1_of_best"]) for r in d["masks"]])
