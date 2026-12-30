"""Visible projected fractions in a common local aperture across probe profiles."""
import json
import numpy as np
from benchmarks.probe11h import OUT,molecule
from benchmarks.visible11h import raster


def profile(u,kind,r,theta):
    if kind=="flat":
        return np.where(u<=r,0.,np.inf)
    t=np.deg2rad(theta)
    if kind=="cone":
        return u/np.tan(t)
    cap=r-np.sqrt(np.maximum(0,(r-u)*(r+u)))
    if kind=="sphere":
        return np.where(u<=r,cap,np.inf)
    if kind!="rounded":
        raise ValueError("Unknown profile")
    return np.where(u<=r*np.cos(t),cap,r*(1-np.sin(t))+(u-r*np.cos(t))/np.tan(t))


def run():
    xyz,radii,owner,info=molecule()
    surfaces=raster(xyz,radii,owner)
    heights=np.load(OUT/"probe.npz")
    specs=json.loads((OUT/"probe.json").read_text())["rows"]
    a=np.arange(-35,35)
    y,x=np.meshgrid(a,a,indexing="ij")
    keep=(2*x+1)**2+(2*y+1)**2<=70**2
    y,x=y[keep],x[keep]
    u=np.hypot(y+.5,x+.5)*.01
    base=json.loads((OUT/"fractions.json").read_text())["0"]
    results=[]
    for k in (0,1,2,3,4,5):
        spec=specs[k]
        g=profile(u,spec["kind"],spec["radius"],spec["angle"])
        h=heights[f"h{k}"]
        rows={}
        for key in base:
            j,i=map(int,key.split(","))
            s=y+40+j*10,x+40+i*10
            gap=h[j,i]+g-surfaces[0][s]
            assert np.min(gap)>=-1e-12
            active=gap<=.1
            if np.any(active):
                ids,c=np.unique(surfaces[1][s][active],return_counts=True)
                rows[key]=dict(zip([info["labels"][v] for v in ids],(c/c.sum()).tolist()))
        if k==0:
            assert rows==base
        results.append(dict(model=k,rows=rows))
    common=set.intersection(*(set(rec["rows"]) for rec in results))
    for row in results:
        multi={s for s,v in row["rows"].items() if len(v)>1}
        print(row["model"],len(row["rows"]),len(multi),len(common),len(common&multi),flush=True)
    (OUT/"local.json").write_text(json.dumps(results,allow_nan=False))


if __name__=="__main__":
    run()
