"""Independent 6IQZ integer-distance oracle for minimum-hop routes."""
from collections import defaultdict, deque
from pathlib import Path
from math import sqrt
import hashlib
import json
import numpy as np


def run():
    raw = Path("benchmarks/structures/6IQZ/6IQZ.pdb").read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    assert digest == "bcb739d4124313fc95b68163e91b044ef8089352d53f95ed5d4a1a90edd8790a"
    records = defaultdict(list)
    for line in raw.decode().splitlines():
        if line.startswith("ATOM  ") or (line.startswith("HETATM") and line[76:78] == "CU"):
            assert line[21] == "A" and line[26] == " " and line[76:78].strip() not in ("H","D")
            name = line[17:20].strip() + line[22:26].strip()
            records[name].append(line)
    coords, sites, choices = [], [], {}
    for name, lines in records.items():
        occ = defaultdict(set)
        for line in lines:
            if line[16] != " ":
                occ[line[16]].add(float(line[54:60]))
        if occ:
            assert all(len(v)==1 for v in occ.values())
            choices[name] = min(occ,key=lambda k:(-max(occ[k]),k))
        for line in lines:
            if line[16] in (" ",choices.get(name)):
                coords.append([int(line[p:p+8].replace(".","")) for p in (30,38,46)])
                sites.append(name)
    assert len(coords)==4257
    points = np.array(coords,dtype=np.int64)
    edges = {}
    for i,xyz in enumerate(points):
        delta = points[:i]-xyz
        sq = np.einsum("ij,ij->i",delta,delta)
        for j in np.flatnonzero(sq<=6000**2):
            if sites[i]!=sites[j]:
                key = tuple(sorted((sites[i],sites[j])))
                edges[key] = min(edges.get(key,6000**2),int(sq[j]))

    def check(limit):
        adj = defaultdict(list)
        for (a,b),d in edges.items():
            if d<=limit:
                adj[a].append(b)
                adj[b].append(a)
        queue = deque(["LYS408"])
        dist = {"LYS408":0}
        paths = defaultdict(int,LYS408=1)
        while queue:
            a = queue.popleft()
            for b in adj[a]:
                if b not in dist:
                    dist[b] = dist[a]+1
                    queue.append(b)
                if dist[b]==dist[a]+1:
                    paths[b]+=paths[a]
        return dict(edges=sum(map(len,adj.values()))//2,hops=dist.get("CU601"),count=paths["CU601"])

    lo,hi = 0,6000**2
    assert not check(lo)["count"] and check(hi)["count"]
    while hi-lo>1:
        mid=(lo+hi)//2
        if check(mid)["count"]:
            hi=mid
        else:
            lo=mid
    return dict(sha256=digest,conformers=choices,nodes=len(records),minimum_A=sqrt(hi)/1000,
                squared_milliangstroms=hi,threshold_edges=[k for k,v in edges.items() if v==hi],
                below=check(lo),at=check(hi),cutoff_A={str(c):check(int(c*1000)**2) for c in (3,3.5,4,4.5,5,6)})


if __name__=="__main__":
    output=Path("results/task_11E/oracle.json")
    output.parent.mkdir(parents=True,exist_ok=True)
    output.write_text(json.dumps(run(),indent=2)+"\n")
