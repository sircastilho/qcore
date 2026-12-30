"""Fixed-endpoint structural sensitivity, public 6IQZ v2.2, standard amino acids and metals."""
import hashlib
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.sparse.csgraph import shortest_path
from qcore_identity import read_structure
from qcore_channels import build_graph, shortest_summary
from qcore_conformations import single_alternates

PDB = Path("benchmarks/structures/6IQZ/6IQZ.pdb")
STARTS = "LYS408 HIS262 ASN193 ALA369 PRO344 HIS139 ASN335 GLN22 PRO423 GLY194 GLN72 VAL384".split()


def calculate(atoms):
    graph = build_graph(atoms,cutoff=4.)
    names = [n["label"] for n in graph["nodes"]]
    assert len(set(names)) == len(names)
    target=names.index("A:CU601:CU")
    adj=np.zeros((len(names),len(names)),dtype=np.int8)
    for edge in graph["edges"]:
        i,j=edge["u"],edge["v"]
        adj[i,j]=adj[j,i]=1
    distance=shortest_path(adj,directed=False,unweighted=True,indices=target,method="D")

    def descend(v):
        if v==target:
            yield [names[v]]
        else:
            for w in np.flatnonzero(adj[v] & (distance==distance[v]-1)):
                for suffix in descend(w):
                    yield [names[v]]+suffix

    routes={}
    for label in STARTS:
        start=names.index("A:"+label)
        paths=sorted(descend(start))
        summary=shortest_summary(graph,start,target)
        assert len(paths)==summary["count"] and summary["hops"]==distance[start]
        assert sorted(set.intersection(*(set(p[1:-1]) for p in paths)))==sorted(names[i] for i in summary["obligatory"])
        routes[label]=paths
    return routes,{tuple(sorted([names[e["u"]],names[e["v"]]])) for e in graph["edges"]}


def run():
    raw=PDB.read_bytes()
    digest=hashlib.sha256(raw).hexdigest()
    assert digest=="bcb739d4124313fc95b68163e91b044ef8089352d53f95ed5d4a1a90edd8790a"
    structure=read_structure(raw.decode(),"pdb",PDB.name)
    cases=[]
    for meta,atoms in single_alternates(structure):
        selected=[a for a in atoms if a.component_class in ("standard_amino_acid","metal_ion")]
        paths,edges=calculate(selected)
        if meta["site"] is None:
            reference,base=paths,edges
            rows=[a.source_row for a in selected]
            continue
        site=meta["site"]
        label=site["component"]+str(site["sequence"])
        changes={s:paths[s] for s in STARTS if paths[s]!=reference[s]}
        cases.append(dict(change=meta,label=label,added=sorted(edges-base),lost=sorted(base-edges),
                          changed_paths=changes,sites=len(selected)))
        print(label,len(edges-base),len(base-edges),[(s,len(reference[s]),len(p),len(reference[s][0])-1,len(p[0])-1) for s,p in changes.items()],flush=True)
    path=Path("results/task_11D/conformations.json")
    path.parent.mkdir(exist_ok=True,parents=True)
    path.write_text(json.dumps(dict(sha256=digest,cutoff_A=4.,selected_rows=rows,default_paths=reference,
                                    default_edges=len(base),single_switches=cases),indent=2))
    fig,(a,b)=plt.subplots(2,1,figsize=(10,4.6),layout="constrained",sharex=True)
    x=np.arange(len(cases))
    a.bar(x-.18,[len(c["added"]) for c in cases],.36,color="#00786c",label="Gained")
    a.bar(x+.18,[len(c["lost"]) for c in cases],.36,color="#bc5720",label="Lost")
    a.legend(frameon=False,ncol=2)
    a.set_ylabel("Edges")
    b.bar(x,[len(c["changed_paths"]) for c in cases],color="#24638c")
    b.set(ylabel="Starts affected / 12",xlabel="Residue switched to its deposited alternative")
    b.set_xticks(x,[c["label"] for c in cases],rotation=45,ha="right",fontsize=9)
    for ax in (a,b):
        ax.spines[["top","right"]].set_visible(False)
        ax.yaxis.set_major_locator(matplotlib.ticker.MaxNLocator(integer=True))
    out=Path("figures/task_11D/conformations.pdf")
    out.parent.mkdir(exist_ok=True,parents=True)
    fig.savefig(out)
    plt.close(fig)


if __name__=="__main__":
    run()
