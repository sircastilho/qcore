"""6IQZ projected disk entry under isolated conformer switches in a fixed PDB frame."""
from pathlib import Path
import json, hashlib
import numpy as np
from scipy.spatial import cKDTree
from scipy.sparse.csgraph import shortest_path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from benchmarks.conformations12d import PDB
from qcore_workflow import coordinates
from qcore_identity import read_structure
from qcore_conformations import single_alternates
from qcore_channels import build_graph, shortest_summary


def scan(atoms, grid, radius):
    xyz = coordinates(atoms)
    amino = np.array([i for i,a in enumerate(atoms) if a.component_class=="standard_amino_acid"])
    # Preserve source order in height ties. Verify against direct norms on a grid subset.
    hits=cKDTree(xyz[amino,:2]).query_ball_point(grid,radius,return_sorted=True)
    picked=np.array([max((int(amino[i]) for i in row),key=lambda i:xyz[i,2],default=-1) for row in hits])
    for j in range(0,len(grid),137):
        options=amino[np.linalg.norm(xyz[amino,:2]-grid[j],axis=1)<=radius]
        assert picked[j]==(options[xyz[options,2].argmax()] if options.size else -1)
    return picked


def summarize(atoms):
    g=build_graph(atoms,cutoff=4.)
    names=[n["label"] for n in g["nodes"]]
    assert len(names)==len(set(names))
    lookup={i:n["label"] for n in g["nodes"] for i in n["indices"]}
    t=names.index("A:CU601:CU")
    adj=np.zeros((len(names),len(names)),int)
    for e in g["edges"]:
        u,v=e["u"],e["v"]
        adj[u,v]=adj[v,u]=1
    d=shortest_path(adj,directed=False,unweighted=True,indices=t,method="D")
    assert np.isfinite(d).all()
    routes={}
    for j in np.argsort(d):
        children=sorted(names[k] for k in np.flatnonzero(adj[j] & (d==d[j]-1)))
        count=sum(routes[c]["count"] for c in children) if children else 1
        routes[names[j]]=dict(hops=int(d[j]),count=count,next=children,
                               signature=hashlib.sha256(repr((names[j],[routes[c]["signature"] for c in children])).encode()).hexdigest())
        if j!=t and j%29==0:
            s=shortest_summary(g,int(j),t)
            assert (count,d[j])==(s["count"],s["hops"])
    return lookup,routes


def run():
    raw=PDB.read_bytes()
    digest=hashlib.sha256(raw).hexdigest()
    assert digest=="bcb739d4124313fc95b68163e91b044ef8089352d53f95ed5d4a1a90edd8790a"
    structure=read_structure(raw.decode(),"pdb",PDB.name)
    radii=[.15,.35]
    cases=[]
    for meta,all_atoms in single_alternates(structure):
        atoms=[a for a in all_atoms if a.component_class in ("standard_amino_acid","metal_ion")]
        lookup,routes=summarize(atoms)
        if meta["site"] is None:
            xy=coordinates(atoms)[:,:2]
            limits=np.stack((np.floor(xy.min(0)*10)-5,np.ceil(xy.max(0)*10)+5)).astype(int)
            grid=np.array([(x,y) for x in range(limits[0,0],limits[1,0]+1) for y in range(limits[0,1],limits[1,1]+1)])/10
            reference={}
            base=routes
        case=dict(meta=meta,disks=[],routes=routes)
        for radius in radii:
            picks=scan(atoms,grid,radius)
            entries=[(atoms[i].source_row,lookup[i]) if i>=0 else (None,None) for i in picks]
            if meta["site"] is None:
                reference[radius]=entries
                continue
            tally=dict(atom=0,residue=0,missing_transition=0,hops=0,route_set=0,fixed_route_set=0)
            changes=[]
            for j,((ra,a),(rb,b)) in enumerate(zip(reference[radius],entries)):
                flags=dict(atom=ra!=rb,residue=bool(a and b and a!=b),missing_transition=bool(a)!=bool(b),
                           hops=bool(a and b and base[a]["hops"]!=routes[b]["hops"]),
                           route_set=bool(a and b and base[a]["signature"]!=routes[b]["signature"]),
                           fixed_route_set=bool(a and base[a]["signature"]!=routes[a]["signature"]))
                if any(flags.values()):
                    changes.append(dict(index=j,after=entries[j],**flags))
                    for k,v in flags.items():
                        tally[k]+=v
            case["disks"].append(dict(radius_nm=radius,tally=tally,changes=changes))
        if meta["site"] is not None:
            cases.append(case)
    assert len(cases)==20
    data=dict(sha256=digest,cutoff_A=4.,target="A:CU601:CU",frame="PDB",grid_nm=grid.tolist(),
              baseline=reference,default_routes=base,cases=cases)
    fig,axs=plt.subplots(1,2,figsize=(9,3.2),layout="constrained")
    keys=list(tally)
    for i,(ax,r) in enumerate(zip(axs,radii)):
        totals=[sum(c["disks"][i]["tally"][k] for c in cases) for k in keys]
        print(r,len(grid),sum(bool(a) for _,a in reference[r]),keys,totals)
        ax.barh(range(6),totals,color=["#176675","#176675","#808080","#10659b","#10659b","#b15a16"])
        ax.set_yticks(range(6),["Atom row","Residue","Entry gained/lost","Hop distance","Route set","Fixed-start routes"])
        ax.invert_yaxis()
        ax.set(xlim=(0,max(totals)*1.3),title=f"Disk radius {r} nm",xlabel="Changed disk–switch pairs")
        ax.spines[["top","right"]].set_visible(False)
        for j,n in enumerate(totals):
            ax.text(n+max(totals)*.02,j,str(n),va="center")
    for p in ("results","figures"):
        Path(p,"task_11E").mkdir(parents=True,exist_ok=True)
    Path("results/task_11E/joint.json").write_text(json.dumps(data,allow_nan=False))
    fig.savefig("figures/task_11E/joint.pdf")


if __name__=="__main__":
    run()
