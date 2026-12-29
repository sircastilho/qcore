"""Independent sparse distances and dense atomic pair checks for 6IQZ."""
from collections import Counter
import numpy as np
from scipy.spatial.distance import cdist
from scipy.sparse.csgraph import shortest_path
from benchmarks.public11 import demo,selection,PDB,build_graph,routes,save,E,plt


def check(atoms, cutoff, water, start="A:LYS408", end="A:CU601:CU"):
    g=build_graph(atoms,cutoff=cutoff,include_water=water)
    labels=[n["label"] for n in g["nodes"]]
    src,dst=labels.index(start),labels.index(end)
    paths=routes(g,src,dst)
    # Dense chunks independent of the production KD tree.
    owner={i:n["id"] for n in g["nodes"] for i in n["indices"]}
    ids=[i for i in owner if atoms[i].tipo_atomo not in ("H","D","T")]
    xyz=np.array([[atoms[i].x,atoms[i].y,atoms[i].z] for i in ids])
    pairs=set()
    for j in range(0,len(ids),256):
        d=cdist(xyz[j:j+256],xyz)
        for r,c in zip(*np.where((d>0)&(d<=cutoff))):
            u,v=owner[ids[r+j]],owner[ids[c]]
            if u<v:
                pairs.add((u,v))
    screened={(e["u"],e["v"]) for e in g["edges"] if "contact" in e["tags"]}
    assert pairs==screened
    adj=np.zeros((len(labels),len(labels)),dtype=np.int8)
    for e in g["edges"]:
        adj[e["u"],e["v"]]=adj[e["v"],e["u"]]=1
    def distance(matrix):
        return shortest_path(matrix,directed=False,indices=src,unweighted=True,method="D")[dst]
    length=distance(adj)
    summary=paths["minimum"]
    assert length==summary["hops"]
    walks=np.eye(len(labels),dtype=np.int64)[src]
    for _ in range(int(length)):
        walks=walks@adj
    assert int(walks[dst])==summary["count"]
    for i,hops in paths["sensitivity"].items():
        masked=adj.copy()
        masked[i,:]=masked[:,i]=0
        assert distance(masked)==(np.inf if hops is None else hops)
    return dict(cutoff=cutoff,water=water,nodes=len(labels),edges=len(g["edges"]),
        contacts=len(pairs),tags=Counter(t for e in g["edges"] for t in e["tags"]),
        hops=summary["hops"],count=summary["count"],
        through={labels[i]:v for i,v in summary["through"].items()},
        obligatory=[labels[i] for i in summary["obligatory"]],
        sensitivity={labels[i]:v for i,v in paths["sensitivity"].items()},
        examples=[[labels[i] for i in path] for path in paths["paths"]])


if __name__=="__main__":
    record,examples,route,labels,protein,src,dst=demo()
    atoms,info=selection(PDB)
    controls=[check(atoms,c,w) for w in (False,True) for c in (3.5,4.,4.5)]
    core=check(protein,4,False)
    for r in [core,*controls]:
        print(*(r[k] for k in ["cutoff","water","nodes","edges","hops","count","obligatory"]))
    trace=record["trace"]["routes_by_source"]
    for item in examples:
        if item["source"] is not None:
            m=trace[str(item["source"])]["minimum"]
            item.update(hops=m["hops"],count=m["count"])
    witnesses=[]
    for u,v in zip(route["paths"][0],route["paths"][0][1:]):
        edge=next(e for e in record["graph"]["edges"] if {e["u"],e["v"]}=={u,v})
        witnesses.append(edge)
    save(E/"sensitivity.json",dict(selection=info,controls=controls,protein_metals=core,
                                    pose_sources=examples,first_path_edges=witnesses))
    fig,(a,b)=plt.subplots(1,2,figsize=(9,4),layout="constrained")
    items=sorted(examples,key=lambda e:e["poses"])
    a.barh([i["label"][2:] for i in items],[i["poses"] for i in items],color="#176293")
    a.set(title="A   Candidate starts",xlabel="Retained poses (count)")
    for w,color in [(False,"#176293"),(True,"#007865")]:
        vals=[r for r in controls if r["water"]==w]
        x=np.arange(3)+(.17 if w else -.17)
        bars=b.bar(x,[r["count"] for r in vals],width=.32,color=color,label="With water" if w else "No water")
        b.bar_label(bars,padding=3)
    b.set_xticks(range(3),["3.5","4.0","4.5"])
    b.set(title="B   Lys408 to Cu601",xlabel="Contact cutoff (Å)",ylabel="All shortest paths (count)")
    b.set_ylim(0,max(r["count"] for r in controls)*1.35)
    b.legend(frameon=False,ncol=2,fontsize=9)
    fig.savefig("figures/task_12/routes.pdf")
