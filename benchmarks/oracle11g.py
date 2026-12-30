"""Raw-PDB reference for the identity projection and copper contact distances."""
from collections import deque
import json
from pathlib import Path
import numpy as np
from benchmarks.redundancy11f import parse


def run():
    digest, choices, names, edges = parse()
    copper = {f"CU{i}" for i in range(601,605)}
    starts = sorted(set(names)-copper)
    assert len(starts) == 535
    records = []
    for line in Path("benchmarks/structures/6IQZ/6IQZ.pdb").read_text().splitlines():
        if line.startswith("ATOM  ") or (line.startswith("HETATM") and line[76:78]=="CU"):
            name = line[17:20].strip()+line[22:26].strip()
            if line[16] in (" ",choices.get(name)):
                records.append((name,[int(line[p:p+8].replace(".","")) for p in (30,38,46)]))
    n = len(records)
    assert n == 4257
    # Integer milliangstroms times n preserve the exact centroid.
    raw = np.array([p for _,p in records],dtype=np.int64)
    xyz = raw*n-raw.sum(axis=0)
    assert abs(xyz).max()+40000*n < 2**30
    x,y,z = xyz.T
    amino = np.array([k not in copper for k,_ in records])
    grid = np.arange(-40,41,dtype=np.int64)*1000*n
    entries = []
    for b in grid:
        row = []
        vertical = (y-b)**2
        for a in grid:
            ids = np.flatnonzero(amino & ((x-a)**2+vertical <= (3500*n)**2))
            row.append(records[ids[z[ids].argmax()]][0] if ids.size else None)
        entries.append(row)
    adj = {k:[] for k in names}
    for (i,j),sq in edges.items():
        if 0 < sq <= 4000**2:
            adj[i].append(j)
            adj[j].append(i)

    def traverse(target, barred):
        q = deque([target])
        depth = {target:0}
        total = {target:1}
        while q:
            i = q.popleft()
            for j in adj[i]:
                if barred and j in copper:
                    continue
                if j not in depth:
                    depth[j] = depth[i]+1
                    total[j] = 0
                    q.append(j)
                if depth[j]==depth[i]+1:
                    total[j] += total[i]
        return {k:dict(hops=depth.get(k),count=total.get(k,0)) for k in starts}

    routes = {mode:{t:traverse(t,mode=="barred") for t in sorted(copper)}
              for mode in ("allowed","barred")}
    return dict(sha256=digest,conformers=choices,centroid_nm=(raw.mean(axis=0)/10000).tolist(),
                axes_nm=(grid/(10000*n)).tolist(),radius_nm=.35,cutoff_A=4,entries=entries,routes=routes)


if __name__=="__main__":
    data = run()
    output = Path("results/task_11G/oracle.json")
    output.parent.mkdir(parents=True,exist_ok=True)
    output.write_text(json.dumps(data,indent=2)+"\n")
    occupied = [v for row in data["entries"] for v in row if v]
    print(len(occupied),len(set(occupied)))
    for target,a in data["routes"]["allowed"].items():
        b = data["routes"]["barred"][target]
        print(target,a["LYS408"],sum(a[k]!=b[k] for k in a),
              sum(a[k]["hops"]!=b[k]["hops"] for k in a))
