"""Render the second synthetic holdout using the supplied rotations and raw sites."""
from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from scipy.spatial import ConvexHull
from scipy.spatial.transform import Rotation
from qcore_workflow import coordinates,selection

def run():
    out = Path("results/task_19")
    record = json.loads((out/"sensitivity.json").read_text())["poses"]["held_out"][2]
    xyz_atoms,_ = selection("benchmarks/structures/6IQZ/6IQZ.pdb",scope="protein-metals")
    xyz = coordinates(xyz_atoms)
    xyz -= xyz.mean(0)
    rotations = [Rotation.from_euler("xyz",record["xyz_degrees"],degrees=True).as_matrix(),
                 Rotation.random(record["samples"]-1,random_state=11).as_matrix()[record["winning_rotation"]-1]]
    centers = [[.2,-.3],record["center_xy_nm"]]
    points = [xyz@r.T for r in rotations]
    colors = ["#00796b","#b5481b"]
    fig,axes = plt.subplots(1,3,figsize=(9,3.3),layout="constrained")
    for i,(p,center,color,entry) in enumerate(zip(points,centers,colors,["true_entry","best_entry"])):
        p[:,:2] += center
        ids = ConvexHull(p[:,:2]).vertices
        poly = p[np.r_[ids,ids[0]],:2]
        axes[0].plot(*poly.T,color=color,lw=1.6,ls=["-","--"][i])
        ax = axes[i+1]
        dx = np.linalg.norm(p[:,:2]-centers[0],axis=1)
        visible = [j for j in np.argsort(p[:,2]) if dx[j]<.86 and xyz_atoms[j].component_class=="standard_amino_acid"]
        ax.scatter(*p[visible,:2].T,c=p[visible,2],cmap="Greys",vmin=-5,vmax=4,s=18,edgecolor="white",lw=.3)
        atom = next(k for k,a in enumerate(xyz_atoms) if a.source_row==record[entry]["row"])
        assert atom==max((j for j in visible if dx[j]<=.35),key=lambda j:p[j,2])
        ax.scatter(*p[atom,:2],s=94,color=color,edgecolor="white",lw=1)
        ax.set(xlim=(-.45,.85),ylim=(-.95,.35),xticks=[-.2,.2,.6],yticks=[-.7,-.3,.1])
        ax.set_title(("Generating" if i==0 else "Best fit")+" · "+record[entry]["residue"],color=color)
    axes[0].set_title("Projected outlines")
    for ax in axes:
        ax.add_patch(Circle(centers[0],.35,fill=False,color="#285196",lw=1.35))
        ax.set(aspect="equal",xlabel="x (nm)",ylabel="y (nm)")
        ax.spines[["top","right"]].set_visible(False)
    folder = Path("docs/article/plots")
    for ext in ("pdf","svg"):
        path = folder/("fig4."+ext)
        fig.savefig(path,metadata={"Date":None} if ext=="svg" else {"CreationDate":None})
        if ext=="svg":
            path.write_text("\n".join(line.rstrip() for line in path.read_text().splitlines())+"\n")
    plt.close(fig)


if __name__=="__main__":
    plt.rcParams["svg.hashsalt"]="qcore19"
    run()
