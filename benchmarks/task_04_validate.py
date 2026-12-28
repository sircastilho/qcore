"""Frame recovery with labelled 3D landmarks and fixed-grid export probes."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import qcore
from benchmarks.task_04_pose import Pose, project
from qcore_spatial import make_grid, partition_atoms

ROOT=Path(__file__).resolve().parents[1]


def probe():
    grid=make_grid({"x":(0,2),"y":(-1,1),"z":(-1,1)},2,1,1)
    def read(atoms):
        index, = [k for k,v in partition_atoms(atoms,grid).items() if v]
        return [atoms[0].x, index[0]]
    atoms=[qcore.Atomo(1,"CA","GLY","A",1,.9999,0,0,0,"C")]
    result={"input":read(atoms)}
    with TemporaryDirectory() as d:
        for fmt in ("pdb","cif"):
            out=Path(d)/f"probe.{fmt}"
            getattr(qcore,f"_export_atoms_{fmt}")(atoms,str(out))
            structure=qcore.ler_estrutura_pdb(out.read_text(),fmt,"probe")
            result[fmt]=read(qcore.converter_estrutura_para_atomos(structure))
    return result


def run():
    x=np.array([[0.,0,0],[3,0,0],[0,2,0],[0,0,1],[1,2,4],[-1,1,2]])
    pose=Pose((31,-58,82),(1,2,1),1,(2,-1,.5))
    y=pose.forward(x)
    # Solve the labelled, rigid 3D case independently by orthogonal Procrustes.
    u,_,vt=np.linalg.svd((x-x.mean(0)).T @ (y-y.mean(0)))
    r=vt.T @ u.T
    assert np.linalg.det(r)>0
    offset=y.mean(0)-r@x.mean(0)
    residuals={"rotation_max_abs":float(abs(r-pose.rotation).max()),
               "landmark_max_A":float(abs(x@r.T+offset-y).max()),
               "inverse_max_A":float(abs(Pose.from_json(pose.to_json()).inverse(y)-x).max())}
    assert max(residuals.values())<1e-12
    data={"input_A":x.tolist(),"pose":json.loads(pose.to_json()),"output_A":y.tolist(),
          "rotation":r.tolist(),"effective_offset_A":offset.tolist(),"errors":residuals,
          "exports":probe(),"projections":{p:project(y,p).tolist() for p in ("xy","xz","yz")}}
    (ROOT/"results/task_04_pose.json").write_text(json.dumps(data,indent=2)+"\n")
    fig,axes=plt.subplots(1,3,figsize=(9,3.35),layout="constrained")
    for ax,plane in zip(axes,("xy","xz","yz")):
        for array,color,label in ((x,"#718091","Input"),(y,"#176a9b","Moved")):
            a,b=project(array,plane).T
            ax.scatter(a,b,color=color,label=label)
            for n,(i,j) in enumerate(zip(a,b)):
                ax.annotate(str(n),(i,j),xytext=(4,3),textcoords="offset points",color=color)
        ax.set(xlabel=plane[0]+" (Å)",ylabel=plane[1]+" (Å)",aspect="equal",xlim=(-2,7),ylim=(-3,7))
        ax.grid(alpha=.2)
    axes[0].legend(fontsize=8,loc="upper left")
    fig.suptitle("Synthetic labelled landmarks   /   orthographic projections")
    folder=ROOT/"figures/task_04"
    folder.mkdir(exist_ok=True)
    for fmt in ("svg","pdf"):
        fig.savefig(folder/f"landmarks.{fmt}")
    plt.close(fig)
    return data


if __name__=="__main__":
    print(run()["errors"])
