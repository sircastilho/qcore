"""Flat disk midpoint convergence at unresolved 11H centers. Lengths in nm."""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from benchmarks.probe11h import molecule, OUT

R=.35


def lens(d,r):
    """Partial overlap of two disks by circular segments."""
    assert abs(R-r)<d<R+r
    t=np.arccos((d*d+R*R-r*r)/(2*d*R))
    u=np.arccos((d*d+r*r-R*R)/(2*d*r))
    return R*R*(t-np.sin(t)*np.cos(t))+r*r*(u-np.sin(u)*np.cos(u))


def count(disks,n):
    """Exact midpoint count by unions of horizontal integer spans."""
    step=2*R/n
    y=(np.arange(n)-n/2+.5)*step
    cap=np.sqrt(np.maximum(0,R*R-y*y))
    spans=[]
    for x0,y0,r in disks:
        sq=r*r-(y-y0)**2
        dx=np.sqrt(np.maximum(sq,0))
        lo=np.ceil(np.maximum(-cap,x0-dx)/step-.5)
        hi=np.floor(np.minimum(cap,x0+dx)/step-.5)
        spans.append((lo,np.where(sq>=0,hi,lo-1)))
    assert 1<=len(spans)<=2
    hits=sum(np.maximum(0,hi-lo+1).sum() for lo,hi in spans)
    if len(spans)==2:
        (l,h),(a,b)=spans
        hits-=np.maximum(0,np.minimum(h,b)-np.maximum(l,a)+1).sum()
    return int(hits)


def run():
    xyz,radii,owner,info=molecule()
    h=np.load(OUT/"probe.npz")["h0"]
    a=np.load(OUT/"visible.npz")["area_0"]
    sizes=70*2**np.arange(12)
    pitch=2*R/sizes
    rows=[]
    for j,i in zip(*np.where((h>0)&(a==0))):
        xy=xyz[:,:2]-[(i-40)/10,(j-40)/10]
        d=np.linalg.norm(xy,axis=1)
        r=np.sqrt(np.maximum(0,radii**2-np.maximum(0,h[j,i]-.1-xyz[:,2])**2))
        ids=np.flatnonzero((r>0)&(d<R+r))
        disks=np.column_stack((xy[ids],r[ids]))
        hits=[count(disks,n) for n in sizes]
        areas=[lens(d[k],r[k]) for k in ids]
        assert max(areas)>0 and hits[0]==0
        rows.append(dict(rc=[int(j),int(i)],sites=[info["protein_rows"][k] for k in ids],
                         residues=[info["labels"][owner[k]] for k in ids],
                         disk_xyr_nm=disks.tolist(),individual_lenses_nm2=areas,
                         area_bounds_nm2=[max(areas),sum(areas)],hits=hits))
    assert len(rows)==34
    sample=np.array([r["hits"] for r in rows])*pitch**2
    single=np.array([len(r["sites"])==1 for r in rows])
    exact=np.array([r["area_bounds_nm2"][0] for r in rows])[single]
    err=np.abs(sample[single]/exact[:,None]-1)
    print(pitch*1000,(sample>0).sum(0),err.max(0),exact.min(),exact.max())
    print([r["residues"] for r in rows if len(r["sites"])>1])
    out=Path("results/task_11I")
    out.mkdir(exist_ok=True,parents=True)
    data=dict(sha256=info["sha256"],pitch_nm=pitch.tolist(),radius_nm=R,gap_nm=.10,
              rows=rows,positive=(sample>0).sum(0).tolist(),max_single_relative_error=err.max(0).tolist())
    (out/"rim.json").write_text(json.dumps(data,indent=2))
    fig,ax=plt.subplots(1,2,figsize=(8,2.7),layout="constrained")
    for a,y,label in zip(ax,[data["positive"],err.max(0)*100],["Resolved centers (of 34)","Max. relative error (%) · 31 lenses"]):
        a.plot(pitch*1000,y,"o-",color="#00776f",ms=4)
        a.set(xscale="log",xlabel="Midpoint pitch (pm)",ylabel=label)
        a.invert_xaxis()
        a.spines[["right","top"]].set_visible(False)
    ax[1].set_yscale("log")
    out=Path("figures/task_11I")
    out.mkdir(exist_ok=True,parents=True)
    fig.savefig(out/"rim.pdf")


if __name__=="__main__":
    run()
