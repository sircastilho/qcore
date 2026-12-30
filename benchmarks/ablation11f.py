"""Isolate changed adjacency at 4 Å. Hybrid graphs are mathematical controls."""
import json
from pathlib import Path
from benchmarks.met11f import load, paths, restrict


def run():
    digest,models=load()
    a,b=[restrict(models[x][0],4.) for x in "AB"]
    assert [n["label"] for n in a["nodes"]]==[n["label"] for n in b["nodes"]]
    starts={n["label"] for n in a["nodes"] if n["kind"]=="residue"}
    def index(graph):
        return {(e["u"],e["v"]):e for e in graph["edges"]}
    left,right=index(a),index(b)
    assert len(left.keys()-right.keys())==len(right.keys()-left.keys())==1
    def signature(edges):
        _,routes=paths(dict(a,edges=list(edges)),4.)
        traces={}
        for node,step in sorted(routes.items(),key=lambda p:p[1]["hops"]):
            traces[node]=(node,tuple(traces[u] for u in step["children"]))
        return traces
    base=signature(left.values())
    changes={}
    for name,edges in [("loss",[left[k] for k in sorted(left.keys()&right.keys())]),
                       ("gain",(left|right).values()),("both",right.values())]:
        trial=signature(edges)
        if name=="loss":
            loss_only=trial
        if name=="both":
            assert all(trial[v]==loss_only[v] for v in starts)
        changes[name]=sorted(v for v in starts if trial[v]!=base[v])
    print({k:len(v) for k,v in changes.items()},len(set(changes["gain"])&set(changes["loss"])))
    out=Path("results/task_11F/ablation.json")
    out.parent.mkdir(exist_ok=True,parents=True)
    out.write_text(json.dumps(dict(sha256=digest,changes=changes),indent=2))


if __name__=="__main__":
    run()
