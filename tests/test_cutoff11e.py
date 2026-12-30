from math import nextafter

import pytest

from benchmarks.cutoff11e import restrict, selection, PDB, build_graph, shortest_summary
from benchmarks.oracle11e import run


def test_6iqz_thresholds_against_integer_oracle():
    reference = run()
    atoms, info = selection(PDB, scope="protein-metals")
    assert info["sha256"] == reference["sha256"]
    graph = build_graph(atoms, cutoff=6.)
    labels = [n["label"] for n in graph["nodes"]]
    assert len(labels) == reference["nodes"]

    def assess(radius):
        g = restrict(graph, radius)
        s = shortest_summary(g, labels.index("A:LYS408"), labels.index("A:CU601:CU"))
        return dict(edges=len(g["edges"]), hops=s["hops"], count=s["count"])

    for radius, expected in reference["cutoff_A"].items():
        assert assess(float(radius)) == expected
    threshold = min((e["witnesses"]["contact"]["distance"] for e in graph["edges"]
                     if "contact" in e["tags"]), key=lambda d:abs(d-reference["minimum_A"]))
    assert threshold == pytest.approx(reference["minimum_A"],rel=0,abs=1e-13)
    assert assess(nextafter(threshold,0.)) == reference["below"]
    assert assess(threshold) == reference["at"]


def test_deposited_only_contact_is_separate():
    edge = dict(tags=["contact","deposited"], witnesses={"contact":{"distance":4.}})
    graph = dict(edges=[edge], nodes=[])
    assert restrict(graph,3.)["edges"] == []
    assert restrict(graph,3.,True)["edges"] == [edge]
    assert restrict(graph,4.)["edges"] == [edge]
