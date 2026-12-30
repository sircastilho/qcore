"""Independent contact-only redundancy. Raw coordinate reader from oracle11e."""
from collections import defaultdict, deque
from pathlib import Path
import hashlib
import json
import numpy as np


def parse():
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

    return digest, choices, sorted(records), edges


def analyze(names, pairs):
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import maximum_flow
    from itertools import combinations
    n = len(names)
    idx = {a:i for i,a in enumerate(names)}
    start, goal = "LYS408", "CU601"
    source, target = n+idx[start], idx[goal]
    cap = np.zeros((2*n,2*n), dtype=np.int32)
    adj = defaultdict(list)
    for i in range(n):
        cap[i,n+i] = 1
    for a,b in pairs:
        cap[n+idx[a],idx[b]] = cap[n+idx[b],idx[a]] = n
        adj[a].append(b)
        adj[b].append(a)
    assert goal not in adj[start]

    def search(block):
        dist, count, paths = {start:0}, {start:1}, {start:[start]}
        queue = deque([start])
        while queue:
            a = queue.popleft()
            for b in adj[a]:
                if b in block:
                    continue
                if b not in dist:
                    dist[b],count[b],paths[b] = dist[a]+1,0,paths[a]+[b]
                    queue.append(b)
                if dist[b] == dist[a]+1:
                    count[b] += count[a]
        return dict(excluded=sorted(block),hops=dist.get(goal),count=count.get(goal,0),example=paths.get(goal))

    flow = maximum_flow(csr_matrix(cap), source, target)
    f = flow.flow.toarray()
    reachable = {source}
    q = [source]
    for i in q:
        for j in np.flatnonzero(cap[i]>f[i]):
            if j not in reachable:
                q.append(j)
                reachable.add(j)
    cut = [a for i,a in enumerate(names) if i in reachable and n+i not in reachable]
    assert len(cut)==flow.flow_value and not search(cut)["count"]
    paths, used = [], set()
    for _ in range(len(cut)):
        path = [start]
        i = source
        while i != target:
            j = int(np.flatnonzero(f[i]>0)[0])
            f[i,j] -= 1
            if j<n:
                b = names[j]
                assert b in adj[path[-1]]
                if b!=goal:
                    assert b not in used
                    used.add(b)
                path.append(b)
            i = j
        paths.append(path)
    candidates = ["HIS398","VAL432","PHE407","VAL409","MET468"]
    assert set(candidates)<=set(names)
    probes = [search(c) for k in range(3) for c in combinations(candidates,k)]
    return dict(edges=len(pairs),cut=cut,internally_disjoint=paths,probes=probes)


if __name__=="__main__":
    digest, choices, names, edges = parse()
    data = {}
    for r in (3.5,4,4.5):
        d = analyze(names,sorted(pair for pair,sq in edges.items() if sq<=int(r*1000)**2))
        data[str(r)] = d
        print(r,d["cut"],[(p["excluded"],p["hops"],p["count"]) for p in d["probes"]])
        if r==4:
            print(d["internally_disjoint"],d["probes"][6])
    path = Path("results/task_11F/redundancy.json")
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(dict(sha256=digest,conformers=choices,cutoff_A=data),indent=2)+"\n")
