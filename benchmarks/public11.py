"""Synthetic 6IQZ footprint and linked contact-route demonstration."""
import json
from pathlib import Path
from collections import Counter
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.path import Path as Polygon
import numpy as np
from scipy.spatial import ConvexHull
from scipy.spatial.distance import pdist
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import shortest_path

from qcore_workflow import selection, coordinates, main, routes_for_poses
from qcore_channels import build_graph, routes
from qcore_orientation import transform

PDB = Path("benchmarks/structures/6IQZ/6IQZ.pdb")
FIX = Path("benchmarks/synthetic/task_11")
D = Path("results/task_11")
E = Path("results/task_12")


def save(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False))


def demo():
    from tempfile import TemporaryDirectory
    for folder in (FIX,D,E,Path("figures/task_11"),Path("figures/task_12")):
        folder.mkdir(parents=True,exist_ok=True)
    atoms, info = selection(PDB,scope="protein-metals")
    assert info["sha256"]=="bcb739d4124313fc95b68163e91b044ef8089352d53f95ed5d4a1a90edd8790a"
    xyz = coordinates(atoms)
    centered = xyz[:,:2]-xyz[:,:2].mean(0)
    hull = centered[ConvexHull(centered).vertices]
    r,c = np.indices((101,101))
    grid = np.stack([(c-50)*.1,(50-r)*.1],axis=-1)
    signal = Polygon(hull).contains_points(grid.reshape(-1,2)).reshape(r.shape)
    np.savetxt(FIX/"footprint.csv",signal.astype(int),fmt="%d",delimiter=",")
    save(FIX/"profile.json",dict(metadata=dict(acquisition_id="synthetic-6iqz-11",
        stage="synthetic",history=[],spatial_unit="nm",unit="binary",
        observable="constructed convex silhouette", origin_xy=[-5,5],
        column_step_xy=[.1,0],row_step_xy=[0,-.1])))
    save(FIX/"surface.json",dict(surface=dict(charge=-1.,hydrophobicity=.5,
        decay_nm=.5,center_nm=[0,0],sigma_nm=1.5),weights=[1,3,3]))
    with TemporaryDirectory() as temp:
        out = Path(temp)/"poses.json"
        main(["orient",str(PDB),str(out),"--scope","protein-metals","--image",
              str(FIX/"footprint.csv"),"--profile",str(FIX/"profile.json"),"--threshold","0.5",
              "--surface",str(FIX/"surface.json"),"--tolerance","0.1","--samples","128"])
        raw=out.read_bytes()
        result=json.loads(raw)
        (D/"poses.json").write_bytes(raw)
        main(["channels",str(PDB),str(Path(temp)/"graph.json"),"--scope","protein-metals",
              "--alignment",str(out),"--disk","0","0","0.35","--target-row","9342"])
        record=json.loads((Path(temp)/"graph.json").read_text())
        save(E/"trace.json",dict(trace=record["trace"],alignment_sha256=record["alignment_sha256"]))
    poses=result["poses"]
    assert poses[0]["center_rc"]==[50,50] and poses[0]["iou"]==1
    cu=info["rows"].index(9342)
    cu_xy=np.array([transform(xyz,result["pivot_nm"],p)[cu,:2] for p in poses])
    print("poses",len(poses),len(set(p["rotation_index"] for p in poses)))
    best=result["surface_order"][0]
    geom=dict(n=len(poses),rotations=len(set(p["rotation_index"] for p in poses)),
              best=poses[0],surface_winner=poses[best],surface_rank_index=best,
              diameter_nm=float(pdist(cu_xy).max()) if len(poses)>1 else 0.)
    save(D/"geometry.json",geom)
    graph=record["graph"]
    trace=record["trace"]
    nodes=graph["nodes"]
    labels=[n["label"] for n in nodes]
    src=trace["poses"][0]["source"]
    target=trace["target"]
    route=trace["routes_by_source"][str(src)]
    counts=Counter(item["source"] for item in trace["poses"])
    examples=[dict(source=n,label=labels[n] if n is not None else None,poses=N)
              for n,N in counts.most_common()]
    print("sources",len(counts),examples[:3], "path",[labels[i] for i in route["paths"][0]])
    save(E/"nodes.json",nodes)
    fig,(a,b)=plt.subplots(1,2,figsize=(9,3.5),layout="constrained")
    a.imshow(signal,extent=(-5.05,5.05,-5.05,5.05),cmap="Blues",vmax=2.8)
    a.scatter(*cu_xy.T,s=10,color="#006a70",alpha=.5)
    a.scatter(*cu_xy[0],marker="*",s=120,color="#c65412")
    a.add_patch(plt.Circle((0,0),.35,fill=False))
    a.set(xlabel="x (nm)",ylabel="y (nm)",title="A   Retained Cu601 projections")
    b.scatter([p["iou"] for p in poses],[p["surface"]["total"] for p in poses],s=10,color="#006a70")
    b.scatter(poses[best]["iou"],poses[best]["surface"]["total"],color="#c65412",marker="*",s=120)
    b.set(xlabel="Footprint IoU",ylabel="Preference score",title="B   Conditional ranking")
    fig.savefig("figures/task_11/public.pdf")
    plt.close(fig)
    return record, examples,route,labels,atoms,src,target


if __name__=="__main__":
    demo()
