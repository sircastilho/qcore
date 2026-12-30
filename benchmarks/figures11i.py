"""Plot conditional projected-area participation and geometric distance diagnostics."""
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from benchmarks.weights11i import OUT,BETAS,Path

def run():
    dest=Path("figures/task_11I")
    dest.mkdir(parents=True,exist_ok=True)
    m=np.load(OUT/"maps.npz")
    data=json.loads((OUT/"summary.json").read_text())
    for shape,k in zip(("flat","sphere","cone","rounded"),range(4)):
        fig,axes=plt.subplots(3,4,figsize=(10,7),layout="constrained",sharex=True,sharey=True)
        for j,r in enumerate(data["radius"]):
            for l,beta in enumerate(BETAS):
                ax=axes[j,l]
                im=ax.imshow(m["eff"][k,j,l],origin="lower",extent=(-4.05,4.05,-4.05,4.05),
                             cmap="viridis",vmin=1,vmax=6,interpolation="nearest")
                ax.set_facecolor("#eeeeee")
                ax.set_xticks([-3,0,3])
                ax.set_yticks([-3,0,3])
                if j==0:
                    ax.set_title(f"β = {beta} nm⁻¹")
                if l==0:
                    ax.set_ylabel(f"{r:.2f} nm aperture")
        fig.colorbar(im,ax=axes,label="Effective residue count",extend="max")
        fig.supxlabel("x (nm)")
        fig.supylabel("y (nm)")
        for ext in ("pdf","svg"):
            fig.savefig(dest/f"{shape}.{ext}")
        plt.close(fig)
    fig,ax=plt.subplots(1,2,figsize=(9,3.2),layout="constrained")
    d=json.loads((OUT/"distance.json").read_text())["cases"]
    for name,marker in zip(["flat","sphere","cone","rounded"],["o","s","^","x"]):
        a=[p for p in d if p["kind"]==name and p["center_nm"]==[0,0]]
        ax[0].plot([p["lift_nm"] for p in a],[p["minimum_nm"] for p in a],marker=marker,label=name)
    ax[0].set(xlabel="Lift (nm)",ylabel="Nearest face clearance (nm)")
    ax[0].legend(frameon=False,fontsize=8)
    for b in BETAS:
        lift=np.linspace(0,.15,101)
        ax[1].plot(lift,np.exp(-b*lift),label=f"{b} nm⁻¹")
    ax[1].set(xlabel="Lift (nm)",ylabel="Vertical weighted area ratio")
    ax[1].legend(frameon=False,fontsize=8)
    for ext in ("pdf","svg"):
        fig.savefig(dest/f"lift.{ext}")
    plt.close(fig)

if __name__=="__main__":
    run()
