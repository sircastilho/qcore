"""Sweep contact cutoffs across distinct synthetic starts with fixed Cu601 target."""
from pathlib import Path
import json
from collections import Counter
from qcore_workflow import selection
from qcore_channels import build_graph, shortest_summary


def run():
    output = Path("results/task_11B")
    output.mkdir(parents=True,exist_ok=True)
    atoms,info = selection("benchmarks/structures/6IQZ/6IQZ.pdb",scope="protein-metals")
    g = build_graph(atoms,cutoff=4.5)
    trace = json.loads(Path("results/task_12/trace.json").read_text())["trace"]
    assert json.loads(Path("results/task_12/nodes.json").read_text()) == json.loads(json.dumps(g["nodes"]))
    names = [n["label"] for n in g["nodes"]]
    starts = sorted(set(p["source"] for p in trace["poses"] if p["source"] is not None))
    destination = trace["target"]
    assert names[destination]=="A:CU601:CU"
    records=[]
    for n in range(70,91):
        cutoff=n/20
        edges=[e for e in g["edges"] if e["distance"]<=cutoff or e["records"]]
        if n in {70,80,90}:
            direct=build_graph(atoms,cutoff=cutoff)
            assert [(e["u"],e["v"]) for e in edges]==[(e["u"],e["v"]) for e in direct["edges"]]
        for src in starts:
            m=shortest_summary(dict(nodes=g["nodes"],edges=edges),src,destination)
            records.append(dict(cutoff=cutoff,start=names[src],hops=m["hops"],paths=m["count"],
                                obligatory=[names[x] for x in m["obligatory"]]))
    data=dict(source_sha256=info["sha256"],target=names[destination],scope=info["scope"],cases=records)
    (output/"cutoffs.json").write_text(json.dumps(data,indent=2))
    for s in (None,"A:LYS408"):
        cases=[r for r in records if s is None or r["start"]==s]
        print(s,len(cases),sum(r["hops"] is None for r in cases),sum(not r["obligatory"] for r in cases),
              Counter(v for r in cases for v in r["obligatory"]).most_common(6))
    print([(r["cutoff"],r["obligatory"]) for r in records if r["start"]=="A:LYS408"])

if __name__=="__main__":
    run()
