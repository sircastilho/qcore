"""Vector diagnostics for paired synthetic fixtures."""
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
FIG = ROOT / "figures/task_03"
BLUE, RED, GOLD, GRAY, METAL = "#2368a0","#b13c48","#b58b16","#718091","#733e91"


def save(fig, name):
    FIG.mkdir(parents=True, exist_ok=True)
    for ext in ("svg","pdf"):
        fig.savefig(FIG/f"{name}.{ext}", metadata={"Date" if ext=="svg" else "CreationDate":None})
    plt.close(fig)


def draw():
    result = json.loads((ROOT/"results/task_03_synthetic_pdb.json").read_text())
    summary = json.loads((ROOT/"results/task_03_validation.json").read_text())
    cu = result["centers"][0]
    fig, (ax,b) = plt.subplots(1,2,figsize=(9,3.3),layout="constrained")
    ax.set_title("Atom name  /  deposited element",loc="left")
    ax.axis("off")
    for i,(label,meaning,col) in enumerate([
            ("GLY CA   /   C","carbon",GRAY), ("CA CA   /   Ca","metal ion",METAL),
            ("HEM FE   /   Fe","cofactor metal",METAL), ("UNK ZN   /   missing","unclassified",GRAY)]):
        y=.85-i*.215
        ax.scatter(.05,y,s=120,color=col)
        ax.text(.12,y,label,va="center")
        ax.text(.67,y,meaning,va="center",color=col)
    ax.set(xlim=(0,1.05),ylim=(0,1))
    b.set_title("Cu101  /  selected contacts",loc="left")
    rows={int(n["atom"]["source_serial"]):n for n in cu["neighbors"]}
    for i,(serial,col) in enumerate(zip([10,9,3,11],[RED,RED,GOLD,GRAY])):
        row=rows[serial]
        b.hlines(i,0,row["distance"],color=col,alpha=.5)
        b.scatter(row["distance"],i,facecolor=col if row["deposited_records"] else "white",edgecolor=col,s=60)
    b.axvline(2.6,ls=":",color=RED)
    b.set(yticks=range(4),yticklabels=["O · LINK conflict","O · secondary","S · first","C · proximity"],xlabel="Distance (Å)",ylim=(-.6,3.6))
    b.spines[["top","right"]].set_visible(False)
    fig.suptitle("Synthetic structures   /   identity and deposited evidence",fontweight="bold")
    save(fig,"identity")
    fig=plt.figure(figsize=(9,3.2),layout="constrained")
    for i,z in enumerate((0,1)):
        ax=fig.add_subplot(1,3,i+1,projection="3d")
        for v in [(1,0,0),(-1,0,0),(0,1,0),(0,-1,z)]:
            ax.plot(*zip((0,0,0),v),color=GRAY)
            ax.scatter(*v,color=BLUE,s=65)
        ax.scatter(0,0,0,color=METAL,s=120)
        ax.set(xlim=(-1,1),ylim=(-1,1),zlim=(-1,1))
        ax.set_axis_off()
        score=summary["square_distortion"][i]["rankings"][0]["rms_angle_degrees"]
        ax.set_title(f"z = {z}   /   RMS {score:.2f}°")
    b=fig.add_subplot(1,3,3)
    b.step(list(map(float,summary["sensitivity"])),list(summary["sensitivity"].values()),where="post",color=RED,lw=2)
    b.set(xlabel="Cu–O screen (Å)",ylabel="First-shell count",yticks=[3,4],ylim=(2.7,4.3))
    fig.suptitle("Synthetic tests   /   square distortion and Cu101 sensitivity",fontweight="bold")
    save(fig,"geometry")
    fig,ax=plt.subplots(figsize=(9,3.2),layout="constrained")
    for x in range(-4,7,2):
        ax.axvline(x,color="#b3c6d6",ls="--")
        if x < 6:
            ax.text(x+1,-.74,f"Cell {(x+8)//2}",ha="center",color=BLUE)
    for a,b in [((-3.5,1),(-2,0)),((2,0),(3.5,1.5))]:
        ax.plot(*zip(a,b),color="#268773",lw=4)
    ax.plot([-2,4],[0,0],color=GRAY,ls=":")
    for x,y,label,col in [(-3.5,1,"His CA",GRAY),(-2,0,"His ND1",BLUE),(0,0,"Cu101",METAL),
                          (2,0,"Cys SG",GOLD),(3.5,1.5,"Cys CB",GRAY),(4,0,"Cu102",METAL)]:
        ax.scatter(x,y,s=130,color=col,zorder=3)
        ax.text(x,y+.24,label,ha="center")
    ax.set(xlim=(-4.5,6.1),ylim=(-1,2.25),xlabel="x (Å)",ylabel="y (Å)",title="Synthetic Cu pair   /   shared sulfur and complete selected residue sites")
    save(fig,"bridge")


if __name__ == "__main__":
    draw()
