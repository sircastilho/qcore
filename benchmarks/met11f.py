"""Conformer-specific contacts and exact shortest-path DAG differences for Met468."""
from pathlib import Path
import json
import hashlib
from collections import deque
from math import dist
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from benchmarks.conformations12d import PDB
from qcore_workflow import coordinates
from qcore_identity import read_structure
from qcore_conformations import single_alternates
from qcore_channels import build_graph, shortest_summary
from benchmarks.cutoff11e import restrict

MET="A:MET468"
TARGET="A:CU601:CU"


def load():
    raw=PDB.read_bytes()
    digest=hashlib.sha256(raw).hexdigest()
    assert digest=="bcb739d4124313fc95b68163e91b044ef8089352d53f95ed5d4a1a90edd8790a"
    models={}
    for meta,atoms in single_alternates(read_structure(raw.decode(),"pdb",PDB.name)):
        if meta["site"] and str(meta["site"]["author_sequence"])!="468":
            continue
        selected=[a for a in atoms if a.component_class in ("standard_amino_acid","metal_ion")]
        g=build_graph(selected,cutoff=6.)
        names=[n["label"] for n in g["nodes"]]
        assert len(set(names))==len(names)
        ids=g["nodes"][names.index(MET)]["indices"]
        alt,={selected[i].altloc for i in ids}
        xyz=coordinates(selected)*10
        pairs={}
        for n in g["nodes"]:
            if n["label"]==MET:
                continue
            for i in ids:
                for j in n["indices"]:
                    key=" ".join([selected[i].nome,n["label"],selected[j].nome])
                    assert key not in pairs
                    pairs[key]=[dist(xyz[i],xyz[j]),selected[i].source_row,selected[j].source_row]
        models[alt]=(g,pairs)
        if len(models)==2:
            break
    return digest,models


def paths(g,r):
    labels=[n["label"] for n in g["nodes"]]
    adj={v:set() for v in labels}
    graph=restrict(g,r)
    for e in graph["edges"]:
        u,v=labels[e["u"]],labels[e["v"]]
        adj[u].add(v)
        adj[v].add(u)
    q=deque([TARGET])
    depth={TARGET:0}
    while q:
        u=q.popleft()
        for v in adj[u]:
            if v not in depth:
                depth[v]=depth[u]+1
                q.append(v)
    routes={}
    for v in sorted(depth,key=depth.get):
        children=sorted(u for u in adj[v] if depth[u]==depth[v]-1)
        routes[v]=dict(hops=depth[v],count=sum(routes[u]["count"] for u in children) or 1,children=children)
    for i in range(0,len(labels),43):
        if labels[i]!=TARGET:
            s=shortest_summary(graph,i,labels.index(TARGET))
            assert (s["hops"],s["count"])==(depth.get(labels[i]),routes.get(labels[i],{}).get("count",0))
    return adj[MET],routes


def run():
    digest,models=load()
    a,b=[models[x][1] for x in "AB"]
    assert a.keys()==b.keys()
    starts=[n["label"] for n in models["A"][0]["nodes"] if n["kind"]=="residue"]
    print("starts",len(starts))
    rows=[]
    for r in [3.,3.5,3.9,4.,4.1,4.5,5.,6.]:
        (na,p),(nb,q)=[paths(models[x][0],r) for x in "AB"]
        for neighbors,pairs in [(na,a),(nb,b)]:
            assert neighbors=={k.split()[1] for k,v in pairs.items() if v[0]<=r}
        changed=set(p)^set(q)
        for v in sorted(p.keys()&q.keys(),key=lambda k:p[k]["hops"]):
            if p[v]!=q[v] or changed.intersection(p[v]["children"]):
                changed.add(v)
        changed=sorted(changed.intersection(starts))
        hops=[v for v in changed if p.get(v,{}).get("hops")!=q.get(v,{}).get("hops")]
        pairs={k:[a[k],b[k]] for k in sorted(a) if (a[k][0]<=r)!=(b[k][0]<=r)}
        print(r,sorted(na-nb),sorted(nb-na),len(changed),len(hops),len(pairs))
        if r==4.:
            print(pairs)
            for v in sorted(changed,key=lambda v:-abs(p[v]["count"]-q[v]["count"]))[:3]:
                print(v,p[v],q[v])
        rows.append(dict(radius=r,lost=sorted(na-nb),gained=sorted(nb-na),pairs=pairs,
                         changed=changed,hops_changed=hops,A=p,B=q))
    for folder in ["results","figures"]:
        Path(folder,"task_11F").mkdir(parents=True,exist_ok=True)
    Path("results/task_11F/met.json").write_text(json.dumps(dict(sha256=digest,starts=starts,rows=rows)))
    fig,ax=plt.subplots(figsize=(8,2.6),layout="constrained")
    for shift,key,color,name in [(-.18,"changed","#16756c","Route set"),(.18,"hops_changed","#c66828","Hop count")]:
        bars=ax.bar([i+shift for i in range(len(rows))],[len(row[key]) for row in rows],width=.36,label=name,color=color)
        ax.bar_label(bars,fontsize=8)
    ax.set_xticks(range(len(rows)),[str(row["radius"]) for row in rows])
    ax.set(xlabel="Contact cutoff (Å, sampled values)",ylabel="Affected residue starts")
    ax.margins(y=.22)
    ax.spines[["top","right"]].set_visible(False)
    ax.legend(ncol=2,loc="upper left",bbox_to_anchor=(0,1.25),frameon=False)
    fig.savefig("figures/task_11F/met.pdf")


if __name__=="__main__":
    run()
