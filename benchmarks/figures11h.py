"""Synthetic height, sampling and visible-area diagnostics."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from benchmarks.probe11h import OUT,FIG


def panels(name,rows,cols,items,low,high,caption):
    fig,axs=plt.subplots(rows,cols,figsize=(3.1*cols+.5,rows*2.9),layout="constrained",squeeze=False)
    for ax,(title,z) in zip(axs.flat,items,strict=True):
        e=4+4/(len(z)-1)
        im=ax.imshow(z,origin="lower",extent=(-e,e,-e,e),interpolation="nearest",
                     cmap="viridis",vmin=low,vmax=high)
        ax.set_facecolor("#edf0f2")
        ax.set_title(title,fontsize=10)
        ax.set_xticks([-3,0,3])
        ax.set_yticks([-3,0,3])
        ax.plot(0,0,"+",color="white",ms=6)
    fig.colorbar(im,ax=axs,label=caption)
    fig.supxlabel("x (nm)")
    fig.supylabel("y (nm)")
    for ext in ("pdf","svg"):
        fig.savefig(FIG/f"{name}.{ext}")
    plt.close(fig)


def run():
    p=np.load(OUT/"probe.npz")
    a=np.load(OUT/"visible.npz")
    panels("tips",2,3,[(title,p[f"h{i}"]) for i,title in [
        (0,"Flat · 0.35 nm"),(2,"Cone · 30°"),(3,"Rounded · 0.35 nm, 30°"),
        (1,"Sphere · 0.35 nm"),(4,"Sphere · 0.70 nm"),(5,"Sphere · 1.40 nm")]],0,6.1,"Apex height (nm)")
    panels("sampling",1,4,[(f"{n*.05:.2f} nm pitch",p["fine"][::n,::n]) for n in (1,2,4,8)],0,6.1,"Apex height (nm)")
    panels("visible",1,3,[(f"Lift {float(x):.2f} nm",a["eff_"+x]) for x in ("0","0.05","0.12")],
           1,3,"Effective residues")


if __name__=="__main__":
    run()
