"""Face-to-sphere separation for nonpenetrating synthetic probes, in nm."""
from pathlib import Path
import json
import numpy as np
from benchmarks.probe11h import SHAPES, molecule, contact


def clearance(rho, z, a, kind, radius=.35, angle=30.):
    """z is site height relative to apex. Negative margins indicate penetration."""
    d,z,a=np.broadcast_arrays(*[np.asarray(x,float) for x in (rho,z,a)])
    if (not all(np.isfinite(x).all() for x in (d,z,a)) or (d<0).any() or (a<0).any()
            or not 0<radius<np.inf or not 0<angle<90):
        raise ValueError("Invalid geometry")
    if kind=="flat":
        return np.hypot(np.maximum(d-radius,0),z)-a
    if kind not in ("sphere","cone","rounded"):
        raise ValueError("Invalid profile")
    t=np.deg2rad(angle)
    r=0. if kind=="cone" else radius
    phi=np.clip(np.arctan2(d,r-z),0,np.pi/2 if kind=="sphere" else np.pi/2-t)
    cap=np.hypot(d-r*np.sin(phi),z-r*(1-np.cos(phi)))
    if kind=="sphere":
        return cap-a
    x=d-r*np.cos(t)
    y=z-r*(1-np.sin(t))
    u=np.maximum(0,x*np.sin(t)+y*np.cos(t))
    return np.minimum(cap,np.hypot(x-u*np.sin(t),y-u*np.cos(t)))-a


def oracle(d,z,a,kind,r,angle):
    """Direct ternary searches on the disk, cap and straight flank separately."""
    t=np.deg2rad(angle)
    def minimize(point,end):
        def objective(u):
            x,y=point(u)
            return np.hypot(x-d,y-z)
        l=np.zeros_like(d)
        h=np.full_like(d,end)
        for _ in range(100):
            m=(2*l+h)/3
            n=(l+2*h)/3
            lower=objective(m)<objective(n)
            h=np.where(lower,n,h)
            l=np.where(lower,l,m)
        return objective((l+h)/2)
    if kind=="flat":
        return minimize(lambda u:(u,0),r)-a
    if kind=="cone":
        r=0.
    cap=minimize(lambda u:(r*np.sin(u),2*r*np.sin(u/2)**2),np.pi/2 if kind=="sphere" else np.pi/2-t)
    if kind=="sphere":
        return cap-a
    x=r*np.cos(t)
    y=r*(1-np.sin(t))
    ray=minimize(lambda u:(x+u,y+u/np.tan(t)),np.hypot(d,z).max()+2*r)
    return np.minimum(cap,ray)-a


def run():
    xyz,a,owner,info=molecule()
    cases=[]
    for center in [(0,0),(0,.5)]:
        d=np.linalg.norm(xyz[:,:2]-center,axis=1)
        for kind,r,t in SHAPES[:4]:
            level=xyz[:,2]+contact(d,a,kind,r,t)
            for lift in (0,.05,.1):
                h=level.max()+lift
                vertical=h-level
                z=xyz[:,2]-h
                gap=clearance(d,z,a,kind,r,t)
                ref=oracle(d,z,a,kind,r,t)
                err=float(abs(ref-gap).max())
                assert err<1e-12 and gap.min()>=-1e-12 and np.all(gap<=vertical+1e-12)
                i=gap.argmin()
                cases.append(dict(center_nm=center,kind=kind,radius_nm=r if kind!="cone" else None,
                    half_angle_deg=t if kind in ("cone","rounded") else None,lift_nm=lift,apex_nm=h,
                    max_error_nm=err,nearest=info["labels"][owner[i]],minimum_nm=float(gap[i]),
                    euclidean_nm=gap.tolist(),vertical_nm=[float(x) if np.isfinite(x) else None for x in vertical]))
                print(center,kind,lift,cases[-1]["nearest"],gap[i],err)
    out=Path("results/task_11I/distance.json")
    out.parent.mkdir(parents=True,exist_ok=True)
    out.write_text(json.dumps(dict(info=info,owner=owner.tolist(),radius_nm=a.tolist(),cases=cases,
        axis="protein_rows",vertical_null="no overlapping projections",absolute_tolerance_nm=1e-12),allow_nan=False))


if __name__=="__main__":
    run()
