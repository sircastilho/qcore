"""Independent scalar aggregation using the raw-PDB 11G reference graph."""
from pathlib import Path
from math import fsum
import json
import numpy as np


def run():
    out=Path("results/task_12G")
    routes=json.loads(Path("results/task_11G/oracle.json").read_text())["routes"]
    zero={k[:-2]:v for k,v in json.loads(Path("results/task_11I/shares.json").read_text()).items() if k.endswith(",0")}
    hops={}
    masks={}
    for s in routes["allowed"]["CU601"]:
        allowed,barred=[[routes[mode][f"CU{n}"][s]["hops"] for n in range(601,605)] for mode in ("allowed","barred")]
        assert allowed==barred and None not in allowed
        hops[s]=allowed
        masks[s]=sum(bit for bit,d in zip((1,2,4,8),allowed) if d==min(allowed))
    report={}
    summary=json.loads((out/"summary.json").read_text())
    for tip in ("flat","sphere","cone","rounded"):
        shares=json.loads(Path(f"results/task_11J/{tip}-shares.json").read_text())
        original=np.load(f"results/task_11J/{tip}.npy")
        assert shares.keys()==zero.keys() and len(shares)==3871
        m=np.full((4,81,81,16),np.nan)
        h=np.full((4,81,81,4),np.nan)
        tv=np.full((3,81,81),np.nan)
        for key,base in zero.items():
            i,j=map(int,key.split(","))
            assert base.keys()==shares[key].keys()
            p={s:[a,*shares[key][s]] for s,a in base.items()}
            for k in range(4):
                m[k,i,j]=[fsum(v[k] for s,v in p.items() if masks[s]==bit) for bit in range(16)]
                h[k,i,j]=[fsum(v[k]*hops[s][t] for s,v in p.items()) for t in range(4)]
                if k:
                    tv[k-1,i,j]=fsum(abs(v[k]-v[k-1]) for v in p.values())/2
        valid=np.isfinite(tv[0])
        with np.load(out/(tip+".npz")) as data:
            ref={"mass":m,"conditional_hops":h,"unreachable":np.where(np.isfinite(h),0.,np.nan)}
            for field,arr in ref.items():
                np.testing.assert_allclose(data[field],arr,atol=1e-12,rtol=0,equal_nan=True)
            errors={field:float(np.nanmax(abs(data[field]-arr))) for field,arr in ref.items()}
        np.testing.assert_allclose(tv[1:],original,atol=1e-12,rtol=0,equal_nan=True)
        reduced=np.abs(np.diff(m,axis=0)).sum(-1)/2
        excess=reduced[:,valid]-tv[:,valid]
        assert excess.max()<1e-12
        np.testing.assert_allclose(reduced[:,valid].mean(1),summary[tip]["mean_tv"],rtol=0,atol=1e-12)
        report[tip]=dict(centers=len(shares),max_errors=errors,max_excess=float(excess.max()),
                         strict_contractions=(excess< -1e-12).sum(1).tolist(),
                         mean_residue_tv=tv[:,valid].mean(1).tolist())
    (out/"independent.json").write_text(json.dumps(report,indent=2,allow_nan=False))
    return report


if __name__=="__main__":
    print(run())
