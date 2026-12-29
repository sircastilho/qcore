"""Compare structural edge screens at fixed endpoints on public 6IQZ."""
from collections import Counter
from pathlib import Path
import json
from tempfile import TemporaryDirectory
from qcore_workflow import demo, selection
from qcore_channels import build_graph, shortest_summary
from qcore_contacts import annotate


def remaining_pair(edge,graph,atoms):
    # Remove only eligible C-C witnesses. Preserve deposited evidence.
    from math import dist
    if edge["records"]:
        return True
    def proxy(a):
        return (a.tipo_atomo.upper()=="C" and a.nome not in {"CA","C"} and
                a.residuo in "ALA VAL LEU ILE MET PHE TRP PRO".split())
    for i in graph["nodes"][edge["u"]]["indices"]:
        for j in graph["nodes"][edge["v"]]["indices"]:
            a,b=atoms[i],atoms[j]
            if (proxy(a) and proxy(b)) or {a.tipo_atomo,b.tipo_atomo} & {"H","D","T"}:
                continue
            if 0 < dist((a.x,a.y,a.z),(b.x,b.y,b.z)) <= graph["cutoff"]:
                return True
    return False


def compare(graph, evidence, starts, target, atoms):
    names = [n["label"] for n in graph["nodes"]]
    if len(set(names)) != len(names):
        raise ValueError("Ambiguous labels in this benchmark")
    assert len(evidence) == len(graph["edges"])
    tagged = []
    for edge, record in zip(graph["edges"],evidence):
        assert (edge["u"],edge["v"]) == (record["u"],record["v"])
        keep = {"deposited","peptide_candidate","disulfide_candidate","metal_donor_candidate"}
        tagged.append((edge,set(edge["tags"]) | set(record["categories"]),bool(keep.intersection(edge["tags"]))))
    controls = {}
    for rule in ["baseline","polar_proximity","ring_proximity","sidechain_carbon","water","carbon_pairs","all_other"]:
        edges = [e for e,t,p in tagged if p or (rule!="all_other" and rule not in t)]
        if rule=="carbon_pairs":
            edges=[e for e,t,p in tagged if "sidechain_carbon" not in t or remaining_pair(e,graph,atoms)]
        g = dict(nodes=graph["nodes"], edges=edges)
        trials = {}
        for start in starts:
            m=shortest_summary(g,names.index(start),names.index(target))
            trials[start] = dict(hops=m["hops"],count=m["count"],
                                 necessary=sorted(names[i] for i in m["obligatory"]))
        controls[rule]=dict(edges=len(edges),trials=trials)
    return controls


def run():
    out=Path("results/task_11C")
    out.mkdir(parents=True,exist_ok=True)
    with TemporaryDirectory() as tmp:
        folder=Path(tmp)/"demo"
        demo(folder)
        record=json.loads((folder/"graph.json").read_text())
        starts=sorted({record["graph"]["nodes"][p["source"]]["label"]
                       for p in record["trace"]["poses"] if p["source"] is not None})
    assert len(starts)==12
    atoms,info=selection("benchmarks/structures/6IQZ/6IQZ.pdb")
    assert info["sha256"]=="bcb739d4124313fc95b68163e91b044ef8089352d53f95ed5d4a1a90edd8790a"
    g=build_graph(atoms)
    ev=annotate(g,atoms)
    names=[n["label"] for n in g["nodes"]]
    counts=Counter(c for row in ev for c in row["categories"])
    controls=compare(g,ev,starts,"A:CU601:CU",atoms)
    base=controls["baseline"]["trials"]
    print(counts)
    for rule, case in controls.items():
        trials=case["trials"]
        case["longer"]=sum(t["hops"] is not None and t["hops"]>base[s]["hops"] for s,t in trials.items())
        case["disconnected"]=sum(t["hops"] is None for t in trials.values())
        case["changed_count"]=sum(t["count"]!=base[s]["count"] for s,t in trials.items())
        print(rule,case["edges"],case["longer"],case["disconnected"],case["changed_count"],trials["A:LYS408"])
    special=next(e for e in ev if {names[e["u"]],names[e["v"]]}=={"A:TRP396","A:HIS398"})
    print(special)
    data=dict(selection=info,labels=names,counts=counts,controls=controls,evidence=ev)
    (out/"contacts.json").write_text(json.dumps(data,allow_nan=False))


if __name__=="__main__":
    run()
