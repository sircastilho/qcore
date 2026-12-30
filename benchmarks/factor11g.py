"""Paired structural sensitivities with fixed baseline surface rankings."""
from pathlib import Path
import json
import hashlib
import numpy as np
from scipy.sparse.csgraph import shortest_path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from benchmarks.met11f import PDB, read_structure, single_alternates, build_graph, coordinates, restrict, shortest_summary


def run():
    source=Path("results/task_11F/pose.json").read_bytes()
    prior=json.loads(source)
    raw=PDB.read_bytes()
    assert hashlib.sha256(raw).hexdigest()==prior["info"]["sha256"]
    shifts=[[0,0],[.1,0],[-.1,0],[0,.1],[0,-.1]]
    cuts=[3.9,4.,4.1]
    targets=[f"A:CU{i}:CU" for i in range(601,605)]
    hops=np.zeros((2,3,256,5,4),int)
    entries=np.zeros((2,256,5),int)
    rows=np.zeros_like(entries)
    for meta,all_atoms in single_alternates(read_structure(raw.decode(),"pdb",PDB.name)):
        if meta["site"] and str(meta["site"]["author_sequence"])!="468":
            continue
        m=int(bool(meta["site"]))
        atoms=[a for a in all_atoms if a.component_class in ("standard_amino_acid","metal_ion")]
        graph=build_graph(atoms,cutoff=4.1)
        if not m:
            names=[n["label"] for n in graph["nodes"]]
        assert [n["label"] for n in graph["nodes"]]==names
        assert {atoms[i].altloc for i in graph["nodes"][names.index("A:MET468")]["indices"]}=={"AB"[m]}
        lookup={i:n["id"] for n in graph["nodes"] for i in n["indices"] if n["kind"]=="residue"}
        ids=np.array(sorted(lookup))
        xyz=coordinates(atoms)-prior["center_nm"]
        for p in prior["poses"]:
            points=xyz[ids]@np.array(p["R"]).T
            for j,shift in enumerate(shifts):
                choices=np.flatnonzero(np.linalg.norm(points[:,:2]-shift,axis=1)<=.35)
                assert len(choices)
                a=ids[choices[np.argmax(points[choices,2])]]
                entries[m,p["id"],j]=lookup[a]
                rows[m,p["id"],j]=atoms[a].source_row
        for c,cut in enumerate(cuts):
            g=restrict(graph,cut)
            adj=np.zeros((len(names),len(names)),int)
            for e in g["edges"]:
                adj[e["u"],e["v"]]=adj[e["v"],e["u"]]=1
            t=[names.index(x) for x in targets]
            d=shortest_path(adj,indices=t,method="D",unweighted=True,directed=False)
            assert np.isfinite(d).all()
            for i in np.unique(entries[m])[::30]:
                for k,v in enumerate(t):
                    assert d[k,i]==shortest_summary(g,int(i),v)["hops"]
            hops[m,c]=d.T[entries[m]]
        if m:
            break
    for p in prior["poses"]:
        assert rows[0,p["id"],0]==p["row"] and hops[0,1,p["id"],0,0]==p["hops"]
    best=hops==hops.min(axis=-1,keepdims=True)
    stats={}
    for key,group in prior["groups"].items():
        z=np.take(best,group,axis=2)
        h=np.take(hops,group,axis=2)
        e=entries[:,group]
        def delta(x,y):
            change=(x!=y).any(axis=-1)
            return [int(change.sum()),change.size]
        def compare(x):
            return [delta(x[:,:,:,1:],x[:,:,:,:1]),delta(x[0],x[1]),delta(x[:,[0,2]],x[:,1:2])]
        stats[key]=dict(shift_met_cut=compare(z),hop_vector=compare(h),
                        shift_entry=int((e[:,:,1:]!=e[:,:,:1]).sum()),met_entry=int((e[0]!=e[1]).sum()),
                        tied=int((z.sum(axis=-1)>1).sum()),n=int(z[...,0].size),
                        unique=(z & (z.sum(axis=-1,keepdims=True)==1)).sum(axis=(0,1,2,3)).tolist())
        print(key,stats[key])
    fig,ax=plt.subplots(figsize=(8,2.7),layout="constrained")
    for i,(name,color) in enumerate(zip(["Disk shift","Met468 A/B","Cutoff change"],["#12669a","#ad5812","#00776f"])):
        ax.bar(np.arange(len(stats))+(i-1)*.24,[100*a/b for a,b in [s["shift_met_cut"][i] for s in stats.values()]],width=.24,color=color,label=name)
    ax.set(xticks=np.arange(len(stats)),xticklabels=list(stats),ylabel="Minimum-hop Cu set\nchanged (%)")
    ax.legend(ncol=3,loc="lower center",bbox_to_anchor=(.5,1),frameon=False)
    ax.spines[["right","top"]].set_visible(False)
    dest=Path("figures/task_11G")
    dest.mkdir(exist_ok=True,parents=True)
    fig.savefig(dest/"factor.pdf")
    plt.close(fig)
    out=Path("results/task_11G")
    out.mkdir(exist_ok=True,parents=True)
    data=dict(prior_sha256=hashlib.sha256(source).hexdigest(),structure=prior["info"]["sha256"],
              groups=prior["groups"],axes=["Met468","cutoff_A","pose","shift_nm","target"],Met468=["A","B"],
              cutoff_A=cuts,shift_nm=shifts,target=targets,hops=hops.tolist(),names=names,entries=entries.tolist(),
              source_rows=rows.tolist(),entry_axes=["Met468","pose","shift_nm"],stats=stats)
    (out/"factor.json").write_text(json.dumps(data,allow_nan=False))


if __name__=="__main__":
    run()
