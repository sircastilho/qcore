"""Resolve 11H missing fractions only where identity or disjoint disks suffice."""
import json
from math import dist
from benchmarks.weights11i import OUT, PRIOR


def recover(row):
    labels=row["residues"]
    if len(set(labels))==1:
        return {labels[0]:1.}
    a,b=row["disk_xyr_nm"]
    if dist(a[:2],b[:2])<a[2]+b[2]:
        raise ValueError("Overlapping components require an occlusion calculation")
    areas=row["individual_lenses_nm2"]
    return {name:area/sum(areas) for name,area in zip(labels,areas,strict=True)}


def run():
    rows=json.loads((OUT/"rim.json").read_text())["rows"]
    base=json.loads((PRIOR/"fractions.json").read_text())["0"]
    new={}
    for row in rows:
        key=",".join(map(str,row["rc"]))
        assert key not in base
        new[key]=recover(row)
        if len(new[key])>1:
            print(key,new[key])
    assert len(base)+len(new)==3880
    (OUT/"recovered.json").write_text(json.dumps(new,indent=2))


if __name__=="__main__":
    run()
