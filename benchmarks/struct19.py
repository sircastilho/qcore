"""Independent raw-record and integer geometry audit of 6IQZ article controls."""
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import tempfile

import numpy as np
from scipy.spatial.distance import cdist
from scipy.spatial import Delaunay
from qcore_pair import run
from qcore_workflow import selection
from qcore_spatial import make_grid, partition_atoms, expand_memberships


def audit():
    path = Path("benchmarks/structures/6IQZ/6IQZ.pdb")
    data = Path("benchmarks/synthetic/task_11")
    records = path.read_text().splitlines()
    raw = {i:l for i,l in enumerate(records,1) if l.startswith("ATOM  ") or
           (l.startswith("HETATM") and l[76:78]=="CU")}
    key = lambda i: raw[i][17:27]
    alt = defaultdict(lambda:defaultdict(list))
    for i,line in raw.items():
        if line[16] != " ":
            alt[key(i)][line[16]].append(int(round(float(line[54:60])*100)))
    chosen = {k:min(groups,key=lambda c:(-Fraction(sum(groups[c]),len(groups[c])),
                                         -len(groups[c]),c)) for k,groups in alt.items()}
    ids = [i for i,l in raw.items() if l[16]==" " or l[16]==chosen[key(i)]]
    atoms,info = selection(path,scope="protein-metals")
    assert ids==info["rows"] and len(ids)==4257
    points = np.array([[int(raw[i][j:j+8].replace(".","")) for j in (30,38,46)] for i in ids])
    xyz = points/1000
    np.testing.assert_array_equal(xyz, [[a.x,a.y,a.z] for a in atoms])
    bounds = dict(zip("xyz",zip(xyz.min(0),xyz.max(0))))
    grid_results = []
    for shape in ((5,5,1),(5,6,1),(7,9,3)):
        parts = partition_atoms(atoms, make_grid(bounds,*shape))
        assert len(parts)==np.prod(shape)
        expanded = expand_memberships(atoms,parts)
        exact = defaultdict(set)
        for i,coords in zip(ids,xyz):
            cell = []
            for x,(a,b),n in zip(coords,bounds.values(),shape):
                x,a,b=map(Fraction,(x,a,b))
                cell.append(min(n-1,n*(x-a)//(b-a)))
            exact[tuple(cell)].add(i)
        for cell,group in parts.items():
            assert sorted(a.source_row for a in group)==sorted(exact[cell])
            residues={key(i) for i in exact[cell]}
            assert [a.source_row for a in expanded[cell]]==[i for i in ids if key(i) in residues]
        grid_results.append(dict(shape=shape,exclusive=len(ids),expanded=sum(map(len,expanded.values()))))
    with tempfile.TemporaryDirectory() as folder:
        dest = Path(folder)/"run"
        run(path,data/"footprint.csv",data/"profile.json",dest,threshold=.5,disk=(0.,0.,.35),
            target_row=9342,surface=data/"surface.json",contacts=True)
        poses = json.loads((dest/"poses.json").read_text())["poses"]
        report=json.loads((dest/"graph.json").read_text())
    nodes=report["graph"]["nodes"]
    label={n["id"]:key(ids[n["indices"][0]]) for n in nodes}
    assert len(set(label.values()))==len(nodes)==539
    assert all(key(ids[i])==label[n["id"]] for n in nodes for i in n["indices"])
    pairs=set()
    for start in range(0,len(ids),100):
        # Integer milliangstrom squares fit exactly in binary64 for these records.
        d=cdist(points[start:start+100],points,"sqeuclidean")
        for i,j in zip(*np.where((d>0)&(d<=4000**2))):
            a,b=key(ids[start+i]),key(ids[j])
            if a<b:
                pairs.add((a,b))
    observed={tuple(sorted([label[e["u"]],label[e["v"]]]))
              for e in report["graph"]["edges"] if "contact" in e["tags"]}
    assert pairs==observed
    full={tuple(sorted([label[e["u"]],label[e["v"]]])) for e in report["graph"]["edges"]}
    graph=defaultdict(set)
    for i,j in full:
        graph[i].add(j)
        graph[j].add(i)
    counts={key(9342):(0,1)}
    while len(counts)<len(graph):
        fresh={}
        for v in graph.keys()-counts.keys():
            options=[counts[u] for u in graph[v] if u in counts]
            if options:
                dist=min(d for d,n in options)
                fresh[v]=(dist+1,sum(n for d,n in options if d==dist))
        if not fresh:
            break
        counts.update(fresh)
    target=np.loadtxt(data/"footprint.csv",delimiter=",")>.5
    y,x=np.indices(target.shape)
    pixels=np.column_stack((x.ravel()-50,50-y.ravel()))*.1
    errors=[]
    for pose,row in zip(poses,report["trace"]["poses"],strict=True):
        xy=(xyz-xyz.mean(0))@np.array(pose["rotation"]).T/10
        r,c=pose["center_rc"]
        xy[:,:2]+=[(c-50)*.1,(50-r)*.1]
        silhouette=Delaunay(xy[:,:2]).find_simplex(pixels)>=0
        assert silhouette.sum()==pose["footprint_pixels"]
        errors.append(abs((silhouette & target.ravel()).sum()/(silhouette | target.ravel()).sum()-pose["iou"]))
        highest=max((p[2],i) for i,p in zip(ids,xy) if raw[i].startswith("ATOM") and p[0]**2+p[1]**2<=.35**2)
        assert highest[1]==row["source_row"]
        minimum=report["trace"]["routes_by_source"][str(row["source"])]["minimum"]
        assert counts[key(highest[1])]==(minimum["hops"],minimum["count"])
    assert len(errors)==54 and max(errors)<1e-12
    return dict(sha256=sha256(path.read_bytes()).hexdigest(),atoms=len(ids),grids=grid_results,
                contact_edges=len(pairs),deposited_only=len(full-pairs),poses=len(errors),
                max_absolute_iou_error=max(errors),distinct_starts=len(report["trace"]["routes_by_source"]))


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    result=audit()
    out=Path("results/task_19/struct.json")
    out.parent.mkdir(exist_ok=True,parents=True)
    out.write_text(json.dumps(result,indent=2)+"\n")
    print(result)
