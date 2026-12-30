from itertools import groupby
import numpy as np

from benchmarks.persistence11f import intervals, selection, build_graph, PDB, restrict, shortest_summary
from benchmarks.redundancy11f import parse, analyze


def test_nested_graph_plateaus():
    rng = np.random.default_rng(116)
    for n in (2,5,15,30):
        graph = {"nodes":[dict(id=i) for i in range(n)], "edges":[]}
        for i,j in rng.permutation(np.array(np.triu_indices(n,1)).T):
            graph["edges"].append(dict(u=int(i),v=int(j)))
        def measure(r):
            s = shortest_summary(dict(graph,edges=graph["edges"][:r]),0,n-1)
            return dict(hops=s["hops"],count=s["count"])
        radii = list(range(len(graph["edges"])+1))
        starts = [next(group) for _,group in groupby(radii,key=measure)]
        runs = intervals(radii,measure)
        assert [x["lo"] for x in runs] == starts
        assert [x["hi"] for x in runs] == starts[1:]+[radii[-1]]
        assert [x["closed"] for x in runs] == [False]*(len(runs)-1)+[True]


def test_redundancy_oracle_and_vertex_cuts():
    digest, _, names, edges = parse()
    atoms, info = selection(PDB,scope="protein-metals")
    assert digest == info["sha256"]
    graph = build_graph(atoms,cutoff=4.5)
    labels = [n["label"].split(":")[1] for n in graph["nodes"]]
    assert sorted(labels) == names
    for r in (3.5,4.,4.5):
        pairs = sorted(pair for pair,sq in edges.items() if sq<=int(r*1000)**2)
        ref = analyze(names,pairs)
        g = restrict(graph,r)
        assert set(pairs) == {tuple(sorted((labels[e["u"]],labels[e["v"]]))) for e in g["edges"]}
        def check(excluded):
            return shortest_summary(g,labels.index("LYS408"),labels.index("CU601"),
                                    excluded=[labels.index(k) for k in excluded])
        for probe in ref["probes"]:
            s = check(probe["excluded"])
            assert (s["hops"],s["count"]) == (probe["hops"],probe["count"])
        assert check(ref["cut"])["hops"] is None
        for node in ref["cut"]:
            assert check(set(ref["cut"])-{node})["count"] > 0
