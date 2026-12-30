"""Compare fixed residue routes to a separate distance-based atom graph on 6IQZ."""
import json
from pathlib import Path
import numpy as np
from scipy.spatial.distance import cdist
from scipy.sparse.csgraph import shortest_path
from qcore_workflow import selection,coordinates
from qcore_channels import build_graph,routes
from qcore_continuity import trace_route


def reference(graph, xyz, path, start, end):
    # Independent proxy only for this five-residue heavy-atom demonstration.
    # Enumerate geometric interfaces directly, then sum local shortest lengths.
    ids=[graph["nodes"][n]["indices"] for n in path]
    links=[]
    for a,b in zip(ids,ids[1:]):
        matrix=cdist(xyz[a],xyz[b])
        i,j=np.unravel_index(matrix.argmin(),matrix.shape)
        links.append((a[i],b[j],float(matrix[i,j])))
    internal=[]
    for group,u,v in zip(ids,[start]+[x[1] for x in links],[x[0] for x in links]+[end]):
        d=cdist(xyz[group],xyz[group])
        d[(d<1.1)|(d>1.85)]=0
        internal.append(float(shortest_path(d,directed=False,method="FW")[group.index(u),group.index(v)]))
    return dict(internal=internal,external=[l[2] for l in links])


def run():
    out=Path("results/task_11D")
    out.mkdir(parents=True,exist_ok=True)
    atoms,info=selection("benchmarks/structures/6IQZ/6IQZ.pdb",scope="protein-metals")
    assert info["sha256"]=="bcb739d4124313fc95b68163e91b044ef8089352d53f95ed5d4a1a90edd8790a"
    xyz=coordinates(atoms)*10
    g=build_graph(atoms)
    s,t=[info["rows"].index(r) for r in [7135,9342]]
    u,v=[next(n["id"] for n in g["nodes"] if i in n["indices"]) for i in (s,t)]
    result=routes(g,u,v,k=5)
    traces=[]
    for path in result["paths"]:
        trace=trace_route(g,atoms,path,start_index=s,end_index=t)
        ref=reference(g,xyz,path,s,t)
        labels=[g["nodes"][n]["label"] for n in path]
        traces.append(dict(labels=labels,trace=trace,reference=ref))
        print(labels,trace["status"],trace["internal_A"],trace["external_A"],trace["total_A"],sum(ref["internal"]))
    data=dict(structure=info,start=7135,end=9342,straight_A=float(np.linalg.norm(xyz[s]-xyz[t])),routes=traces)
    (out/"continuity.json").write_text(json.dumps(data,indent=2,allow_nan=False))
    for row in traces:
        trace,ref=row["trace"],row["reference"]
        assert trace["status"]=="resolved"
        np.testing.assert_allclose(trace["internal_A"],sum(ref["internal"]),atol=1e-9,rtol=0)
        np.testing.assert_allclose(trace["external_A"],sum(ref["external"]),atol=1e-9,rtol=0)
        assert trace["total_A"]>=data["straight_A"]
    return data

if __name__=="__main__":
    run()
