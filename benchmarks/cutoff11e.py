"""Compare contact thresholds with and without deposited-only edges."""
import json
from pathlib import Path
from bisect import bisect_left
from qcore_channels import build_graph, shortest_summary
from qcore_workflow import selection
from benchmarks.conformations12d import STARTS, PDB


def restrict(graph, radius, deposited=False):
    return dict(nodes=graph["nodes"], edges=[
        e for e in graph["edges"]
        if (("contact" in e["tags"] and e["witnesses"]["contact"]["distance"] <= radius)
            or (deposited and "deposited" in e["tags"]))])


def run():
    atoms, info = selection(PDB, scope="protein-metals")
    assert info["sha256"] == "bcb739d4124313fc95b68163e91b044ef8089352d53f95ed5d4a1a90edd8790a"
    graph = build_graph(atoms, cutoff=6.)
    labels = [n["label"] for n in graph["nodes"]]
    assert len(labels) == len(set(labels))
    target = labels.index("A:CU601:CU")
    def measure(g, name="LYS408"):
        s = shortest_summary(g, labels.index("A:"+name), target)
        return dict(hops=s["hops"], count=s["count"], obligatory=[labels[i] for i in s["obligatory"]])
    rows = []
    for radius in (3.,3.5,3.9,4.,4.1,4.5,5.,6.):
        direct = build_graph(atoms, cutoff=radius)
        for deposited in (False, True):
            g = restrict(graph, radius, deposited)
            assert {(e["u"],e["v"]) for e in g["edges"]} == {
                (e["u"],e["v"]) for e in direct["edges"] if deposited or "contact" in e["tags"]}
            results = {name:measure(g,name) for name in STARTS}
            rows.append(dict(radius=radius, deposited=deposited, edges=len(g["edges"]), results=results))
            print(radius,deposited,len(g["edges"]),results["LYS408"])
    # The hop count never increases as the radius grows. While it is fixed,
    # the set of shortest paths can only grow. Thus a count plateau is exact.
    radii = sorted({e["witnesses"]["contact"]["distance"] for e in graph["edges"] if "contact" in e["tags"]})
    def rank(r):
        s = measure(restrict(graph,r))
        return (-(s["hops"] or float("inf")),s["count"])
    thresholds = {}
    for name,key in zip(("connected","four_hops","two_routes","next_change"),[(-len(labels),1),(-4,1),(-4,2),(-4,3)]):
        i = bisect_left(radii,key,key=rank)
        thresholds[name] = radii[i] if i < len(radii) else None
    events = []
    for radius in thresholds.values():
        matches = []
        for edge in graph["edges"]:
            w = edge["witnesses"].get("contact")
            if w and w["distance"] == radius:
                matches.append([(atoms[i].residuo,atoms[i].nome,atoms[i].source_row) for i in w["indices"]])
        from math import nextafter
        events.append(dict(radius=radius, pairs=matches,
                           before=measure(restrict(graph,nextafter(radius,0.))),
                           at=measure(restrict(graph,radius))))
        print(events[-1])
    out = Path("results/task_11E")
    out.mkdir(parents=True,exist_ok=True)
    (out/"cutoff.json").write_text(json.dumps(dict(info=info,rows=rows,thresholds=thresholds,events=events),indent=2))


if __name__ == "__main__":
    run()
