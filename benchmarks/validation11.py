"""Independent point-in-polygon and translation oracle on synthetic maps only."""
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import numpy as np
from qcore_maps import load_map

ROOT = Path(__file__).resolve().parents[1]
SEED = 11481
RC = np.array([20, 27])
SHAPE = 46, 53
# Convex vertices in ccw order; varying heights for the asymmetric control.
XYZ = np.array([[-1.21,-.69,.18],[.72,-.89,-.23],[1.12,.08,.04],
                [.34,1.04,.21],[-.79,.62,-.19]])
META = dict(acquisition_id='synthetic-11', observable='synthetic silhouette', unit='1',
            spatial_unit='angstrom', stage='synthetic', history=[],
            origin_xy=[34.,-7.], column_step_xy=[0,.8], row_step_xy=[-1.1,0])


def matrix(x,z):
    a,b = np.deg2rad([x,z])
    c,s = np.cos(a), np.sin(a)
    u,v = np.cos(b), np.sin(b)
    return np.array([[u,-v*c,v*s],[v,u*c,-u*s],[0,s,c]])


ROT = np.array([matrix(*pair) for pair in [(0,0),(30,37),(-30,37),(10,90),(0,180)]])


def raster(points, rot, radius=0.):
    """Explicit directed-edge side tests, Euclidean segment distances, no hull library."""
    poly = ((points-points.mean(axis=0)) @ rot.T)[:,:2]
    row,col = np.indices(SHAPE)
    xy = np.stack([-0.11*(row-RC[0]), .08*(col-RC[1])],axis=-1)
    inside = np.ones(SHAPE,bool)
    distance = np.full(SHAPE,np.inf)
    for a,b in zip(poly,np.roll(poly,-1,axis=0)):
        d = b-a
        p = xy-a
        inside &= d[0]*p[:,:,1]-d[1]*p[:,:,0] >= 0
        segment = np.clip((p@d)/(d@d),0,1)
        distance = np.minimum(distance,np.linalg.norm(p-segment[:,:,None]*d,axis=-1))
    mask = inside | (distance <= radius)
    assert not (mask[[0,-1]].any() or mask[:,[0,-1]].any())
    return mask


def oracle(points, target, radius=0., tolerance=0.):
    """Count pixel pairs by relative shift. Outside-image model area stays in union."""
    values = {}
    for i,rotation in enumerate(ROT):
        model = raster(points,rotation,radius)
        deltas = np.argwhere(target)[:,None,:]-np.argwhere(model)
        shape=tuple(2*np.array(SHAPE)-1)
        bins=np.bincount(np.ravel_multi_index((deltas.reshape(-1,2)+np.array(SHAPE)-1).T,shape))
        used=np.flatnonzero(bins)
        counts=bins[used]
        shifts=np.array(np.unravel_index(used,shape)).T-np.array(SHAPE)+1
        for (r,c),n in zip(shifts+RC,counts):
            values[i,int(r),int(c)] = float(n/(target.sum()+model.sum()-n))
    peak = max(values.values())
    return {k:v for k,v in values.items() if v >= peak-tolerance-1e-13}


def make_map(image):
    with TemporaryDirectory() as tmp:
        path = Path(tmp)/'map.csv'
        np.savetxt(path,image,delimiter=',')
        return load_map(path,META)


def run():
    from qcore_orientation import search,transform
    clean = raster(XYZ, ROT[1])
    noisy = np.random.default_rng(SEED).normal(clean.astype(float),.32)
    noisy[:4,:] = 2.
    noisy[-3:,:] = np.nan
    roi = np.ones(SHAPE,bool)
    roi[:4] = False
    planar = XYZ.copy()
    planar[:,2]=0.
    cases = {}
    for name,points,image,threshold,radius,tol in [
            ('clean',XYZ,clean,.5,0.,0.),
            ('noisy',XYZ,noisy,.5,0.,.02),
            ('low_threshold',XYZ,noisy,.3,0.,.02),
            ('high_threshold',XYZ,noisy,.7,0.,.02),
            ('broadened',XYZ,raster(XYZ,ROT[1],.14),.5,.14,0.),
            ('radius_ignored',XYZ,raster(XYZ,ROT[1],.14),.5,0.,.02),
            ('ambiguous',planar,raster(planar,ROT[1]),.5,0.,0.)]:
        target = (image >= threshold) & roi & np.isfinite(image)
        expected = oracle(points,target,radius,tol)
        result = search(make_map(image),points,threshold=threshold,roi=roi,
                        rotations=ROT,broadening_nm=radius,tolerance=tol)
        observed = {(p['rotation_index'],*p['center_rc']):p['iou'] for p in result['poses']}
        assert set(observed)==set(expected), (name,set(observed)^set(expected))
        for key in expected:
            np.testing.assert_allclose(observed[key],expected[key],atol=1e-12,rtol=0.)
        best = result['poses'][0]
        cases[name] = dict(peak=result['best_iou'],center=best['center_rc'],
                           winner=best['rotation_index'], retained=len(observed),
                           projected_pixels=int(target.sum()),threshold=threshold,
                           broadening_nm=radius,tolerance=tol,
                           poses=[[int(i),int(r),int(c),s] for (i,r,c),s in observed.items()])
        if name=='ambiguous':
            hidden = np.array([[*planar.mean(0)[:2],.2]])
            probes = [transform(hidden,result['pivot_nm'],p)[0,:2] for p in result['poses']]
            assert len(probes)==2
            cases[name]['hidden_displacement_nm']=float(np.linalg.norm(probes[0]-probes[1]))
            np.testing.assert_allclose(cases[name]['hidden_displacement_nm'],.2)
        if name=='clean':
            np.testing.assert_allclose(best['center_xy_nm'],[1.2,1.46])
    return cases


if __name__=='__main__':
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    cases=run()
    out=ROOT/'results/task_11/validation.json'
    out.parent.mkdir(parents=True,exist_ok=True)
    out.write_text(json.dumps(dict(preliminary="First rendering failed without DISPLAY. Switched to Agg after numerical checks passed.",seed=SEED,xyz_nm=XYZ.tolist(),rotations=ROT.tolist(),
                                   metadata=META,cases=cases),indent=2))
    fig,axes=plt.subplots(1,3,figsize=(10,3.25),layout='constrained')
    clean=raster(XYZ,ROT[1])
    noisy=np.random.default_rng(SEED).normal(clean.astype(float),.32)
    noisy[:4]=2.
    noisy[-3:]=np.nan
    for ax,data,title in zip(axes,[clean,noisy],['A   Known silhouette','B   Noisy input']):
        ax.imshow(data,cmap='Blues',vmin=0,vmax=1,interpolation='nearest')
        ax.set(title=title,xlabel='Column',ylabel='Row')
        ax.scatter(*RC[::-1],c='#cf6029',marker='+',s=90)
    axes[1].axhspan(-.5,3.5,color='.75')
    axes[1].axhspan(42.5,45.5,color='.75')
    ax=axes[2]
    labels=['Clean','Noisy 0.5','Noisy 0.3','Noisy 0.7','Radius fit','Radius omitted','Planar']
    ax.barh(labels,[val['peak'] for val in cases.values()],color=['#205c97','#00776f','#00776f','#00776f','#205c97','#cf6029','#205c97'])
    ax.invert_yaxis()
    ax.set(title='C   Best overlap',xlabel='Intersection over union',xlim=(0,1))
    for ax in axes:
        ax.tick_params(labelsize=8)
    figpath=ROOT/'figures/task_11/validation.pdf'
    figpath.parent.mkdir(parents=True,exist_ok=True)
    fig.savefig(figpath)
