"""First-contact target sensitivity for the fixed 11G graph."""
import json
import numpy as np
from benchmarks.probe11h import OUT


def run():
    data=json.loads((OUT/"probe.json").read_text())
    graph=json.loads((OUT.parent/"task_11G/maps.json").read_text())
    for key in ("sha256","rows","altloc"):
        assert data["info"][key]==graph["info"][key]
    labels=data["info"]["labels"]
    assert len(labels)==len(set(labels))==535 and graph["cutoff_A"]==4
    hops=np.array([[graph["routes"]["allowed"][cu][k]["hops"] for cu in graph["centers"]] for k in labels])
    bits=(hops==hops.min(1,keepdims=True))@np.array([1,2,4,8])
    p=np.load(OUT/"probe.npz")
    base=p["entry0"]
    rows=[]
    for i,row in enumerate(data["rows"]):
        assert not row["ties"]
        t=p[f"entry{i}"]
        ok=(base>=0)&(t>=0)
        rows.append(dict(center=hops[t[40,40]].tolist(),common=int(ok.sum()),
                         changed=int(np.count_nonzero(bits[t[ok]]!=bits[base[ok]]))))
    print(rows)
    (OUT/"targets.json").write_text(json.dumps(rows,indent=2))


if __name__=="__main__":
    run()
