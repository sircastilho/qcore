"""Projected visible area fractions under a vertically lifted flat tip."""
import json
import numpy as np
from benchmarks.probe11h import molecule,OUT


def raster(xyz,radii,owner,pitch=.01,half=440):
    axis=(np.arange(-half,half)+.5)*pitch
    z=np.full((len(axis),)*2,-np.inf)
    index=np.full(z.shape,-1)
    for (x,y,h),r,k in zip(xyz,radii,owner,strict=True):
        i,j=np.searchsorted(axis,[x-r,x+r],side="left")
        u,v=np.searchsorted(axis,[y-r,y+r],side="left")
        s=np.s_[u:v+1,i:j+1]
        sq=r*r-(axis[i:j+1]-x)**2-(axis[u:v+1,None]-y)**2
        height=h+np.sqrt(np.maximum(0,sq))
        hit=(sq>=0)&(height>z[s])
        index[s][hit]=k
        z[s][hit]=height[hit]
    return z,index


def run():
    xyz,radii,owner,info=molecule()
    heights=np.load(OUT/"probe.npz")["h0"]
    surface,index=raster(xyz,radii,owner)
    offsets=np.arange(-35,35)
    y,x=np.meshgrid(offsets,offsets,indexing="ij")
    ok=(2*x+1)**2+(2*y+1)**2<=70**2
    y,x=y[ok],x[ok]
    arrays={}
    records={}
    for lift in (0,.05,.12):
        eff=np.full(heights.shape,np.nan)
        areas=np.zeros_like(heights)
        rows={}
        for j,i in zip(*np.nonzero(heights)):
            s=(y+40+10*j,x+40+10*i)
            gap=heights[j,i]-surface[s]
            assert gap.min()>=-1e-12
            active=gap+lift<=.1
            if active.any():
                ids,counts=np.unique(index[s][active],return_counts=True)
                assert ids.min()>=0
                shares=counts/counts.sum()
                eff[j,i]=1/(shares@shares)
                areas[j,i]=counts.sum()*.01**2
                rows[f"{j},{i}"]=dict(zip([info["labels"][k] for k in ids],shares.tolist()))
        print(lift,len(rows),int((eff>1).sum()),areas.sum(),np.nanmax(eff) if rows else None)
        records[str(lift)]=rows
        arrays[f"eff_{lift}"]=eff
        arrays[f"area_{lift}"]=areas
    assert np.all(arrays["area_0.05"]<=arrays["area_0"]) and not records["0.12"]
    for series in json.loads((OUT/"area.json").read_text())["cases"]:
        row=next(r for r in series if r["pitch_nm"]==.01)
        i,j=np.rint(np.array(row["center_nm"])*10+40).astype(int)
        assert row["fraction"]==records["0"][f"{j},{i}"]
    np.savez_compressed(OUT/"visible.npz",**arrays)
    (OUT/"fractions.json").write_text(json.dumps(records,allow_nan=False))


if __name__=="__main__":
    run()
