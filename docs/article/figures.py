"""Run python -m docs.article.figures from the checkout root."""
from pathlib import Path
from hashlib import sha256
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from benchmarks.interval13i import branches
from benchmarks.gain13k import CASES
from benchmarks.stability14 import SHAPES
from qcore_stability import assess, axial_neighbors

OUT = Path(__file__).parent/"plots"
INK, BLUE, GREEN, AMBER, GRAY = "#17354b", "#1666a8", "#008364", "#ce6517", "#d3dce2"


def save(fig, name):
    for ext in ("pdf", "svg"):
        fig.savefig(OUT/f"{name}.{ext}", metadata={"Date": None} if ext=="svg" else {"CreationDate": None})
    svg = OUT/f"{name}.svg"
    svg.write_text("\n".join(line.rstrip() for line in svg.read_text().splitlines())+"\n")
    plt.close(fig)


def partition():
    fig, axes = plt.subplots(1,3,figsize=(8,2.7),layout="constrained")
    # Synthetic sites, with one atom located exactly on the internal face.
    x = np.array([[.12,.29,.51,.68],[.63,.81,1,1.25],[1.27,1.52,1.68,1.85]])
    y = np.array([[.8,.68,.79,.72],[.43,.52,.39,.47],[.16,.22,.13,.24]])
    right = x >= 1
    masks = [~right,np.broadcast_to((~right).any(1)[:,None],x.shape),
             np.broadcast_to(right.any(1)[:,None],x.shape)]
    titles = ["A   Atomic ownership","B   Left expansion","C   Right expansion"]
    for j,(ax, mask, title) in enumerate(zip(axes,masks,titles)):
        ax.set_title(title)
        ax.set(xlim=(0,2),ylim=(0,1),xticks=[0,1,2],yticks=[])
        ax.axvspan(0,1,color=BLUE,alpha=.08 if j!=2 else .02)
        ax.axvspan(1,2,color=BLUE,alpha=.02 if j==1 else .13)
        ax.axvline(1,color=AMBER,lw=1.4,ls="--")
        for i,(u,v) in enumerate(zip(x,y)):
            ax.plot(u,v,color="#7c919e",lw=1.5)
            colors = np.where(mask[i],BLUE if not j else GREEN,INK if not j else GRAY)
            ax.scatter(u,v,s=74,c=colors,edgecolors="white",linewidth=.8,zorder=4)
            ax.text(u[0],v[0]+.08,f"R{i+1}",ha="center",fontsize=9)
        ax.set_xlabel("6 left  /  6 right" if j==0 else f"{mask.sum()} atoms   ·   2 residues")
    save(fig,"fig1")


def stability():
    expected = json.loads(Path("benchmarks/stability14_inputs.json").read_text())
    profiles = []
    for shape in SHAPES:
        path = Path("results/task_12G")/f"{shape}.npz"
        if sha256(path.read_bytes()).hexdigest() != expected[str(path)]:
            raise ValueError(f"Input mismatch for {path}")
        with np.load(path) as data:
            profiles.append(data["mass"])
    p = np.stack(profiles)
    grid = np.concatenate([p[0,:1],p[:,1:].reshape(12,81,81,16)])
    maps = [assess(case.reshape(len(case),-1,16))["common"].reshape(81,81)
            for case in (p[:,2],grid,axial_neighbors(grid))]
    mask = np.isfinite(maps).all(axis=0)
    assert mask.sum()==3638
    fig, axes = plt.subplots(1,3,figsize=(8,3.12),layout="constrained",sharey=True)
    for ax,m,title in zip(axes,maps,["A   Contact","B   All weights","C   With offsets"]):
        ax.set_facecolor("#e6e9ec")
        im = ax.imshow(np.where(mask,m,np.nan),origin="lower",extent=(-4.05,4.05,-4.05,4.05),
                       interpolation="nearest",vmin=0,vmax=1,cmap="viridis")
        ax.set(xlabel="x (nm)",xticks=[-4,-2,0,2,4],yticks=[-4,-2,0,2,4])
        ax.set_title(title)
        ax.text(.04,.96,f"{m[mask].mean():.2%}",transform=ax.transAxes,va="top",
                fontsize=9,weight="bold",bbox=dict(facecolor="white",edgecolor="none",pad=2))
    axes[0].set_ylabel("y (nm)")
    fig.colorbar(im,ax=axes,orientation="horizontal",label="Common mass",shrink=.70,aspect=50,pad=.03)
    save(fig,"fig2")


def sensitivity():
    fig,(ax,bx) = plt.subplots(1,2,figsize=(8,3.25),layout="constrained")
    x = np.geomspace(.05,12,1001)
    ax.plot(x,1.96*x/(x*x+.48*x+.74**2),color=INK,lw=2)
    ax.axhspan(.4,.6,color=AMBER,alpha=.16)
    bounds = branches(.4,.6)
    for label,color in zip(("small","large"),(BLUE,GREEN)):
        lo,hi = bounds[label]
        ax.axvspan(lo,hi,color=color,alpha=.22)
        ax.text(np.sqrt(lo*hi),.1,label,ha="center",color=color,weight="bold")
    ax.axvline(.74,color=INK,ls=":",lw=1)
    ax.set(xscale="log",xlim=(.05,12),ylim=(0,1.05),xlabel="Unknown contact width (eV)",
           ylabel="Conductance / maximum",title="A   Two admissible width ranges")
    a,b,(lo,hi) = CASES["overlap"]
    g = np.array([lo,hi])
    bx.fill_between(a*g,b*lo,b*hi,color=BLUE,alpha=.18,label="Separate gains")
    bx.plot(a*g,b*g,"o-",color=GREEN,lw=2,label="Shared gain")
    bx.plot([.3,.85],[.3,.85],"--",color=AMBER,label="Equal signals")
    bx.set(xlim=(.32,.83),ylim=(.32,.83),xlabel="Normalized signal A",ylabel="Normalized signal B",
           title="B   Feasible signal pairs")
    bx.legend(frameon=False,loc="lower right",fontsize=8.5)
    save(fig,"fig3")


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True)
    with plt.rc_context({"font.size":9.5,"axes.titlesize":11,"axes.titleweight":"bold",
                         "axes.titlepad":9,"axes.spines.top":False,"axes.spines.right":False,
                         "text.color":INK,"axes.labelcolor":INK,"axes.edgecolor":"#8295a2",
                         "xtick.color":INK,"ytick.color":INK,"pdf.fonttype":42,
                         "svg.hashsalt":"qcore-article"}):
        partition()
        stability()
        sensitivity()
