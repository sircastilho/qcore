"""Upper disk contact maps. Synthetic coordinates in the deposited frame."""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from scipy.sparse.csgraph import shortest_path
from benchmarks.cutoff11e import selection, PDB, restrict, build_graph
from benchmarks.joint11e import scan, coordinates

CENTERS = ["CU601","CU602","CU603","CU604"]


def compare_shifts(entry, hops, winners, step):
    """Count unordered axial pairs once. No periodic wrapping."""
    if type(step) is not int or not 0 < step < min(entry.shape):
        raise ValueError("Invalid grid offset")
    totals = dict(pairs=0,missing_transition=0,paired=0,residue=0,hops=0,winners=0)
    for axis in (0,1):
        def pair(x):
            y = x.swapaxes(0,axis)
            return y[:-step],y[step:]
        a,b = pair(entry)
        h,k = pair(hops)
        u,v = pair(winners)
        both = (a>=0)&(b>=0)
        totals["pairs"] += a.size
        totals["missing_transition"] += np.count_nonzero((a>=0)!=(b>=0))
        totals["paired"] += np.count_nonzero(both)
        totals["residue"] += np.count_nonzero(both & (a!=b))
        totals["hops"] += np.count_nonzero(both & np.any(h!=k,axis=-1))
        totals["winners"] += np.count_nonzero(both & (u!=v))
    return {k:int(v) for k,v in totals.items()}


def compute():
    atoms,info = selection(PDB,scope="protein-metals")
    assert info["sha256"]=="bcb739d4124313fc95b68163e91b044ef8089352d53f95ed5d4a1a90edd8790a"
    graph=restrict(build_graph(atoms),4.)
    labels=[n["label"].split(":")[1] for n in graph["nodes"]]
    assert len(set(labels))==len(labels)==539
    owner={i:n["id"] for n in graph["nodes"] for i in n["indices"]}
    axis=np.arange(-40,41)/10
    grid=np.stack(np.meshgrid(axis,axis),axis=-1)
    pivot=coordinates(atoms).mean(0)
    pick=scan(atoms,grid.reshape(-1,2)+pivot[:2],.35)
    entry=np.array([owner.get(i,-1) for i in pick]).reshape(grid.shape[:2])
    rows=np.array([atoms[i].source_row if i>=0 else -1 for i in pick]).reshape(entry.shape)
    valid=entry>=0
    adj=np.zeros((len(labels),)*2,dtype=np.uint8)
    for e in graph["edges"]:
        i,j=e["u"],e["v"]
        adj[i,j]=adj[j,i]=1
    routes={}
    maps={}
    for policy in ("allowed","barred"):
        routes[policy]={}
        hops=np.full((*entry.shape,4),-1,dtype=int)
        counts=np.zeros_like(hops)
        for index,cu in enumerate(CENTERS):
            target=labels.index(cu)
            g=adj.copy()
            if policy=="barred":
                for other in set(CENTERS)-{cu}:
                    i=labels.index(other)
                    g[i,:]=g[:,i]=0
            d=shortest_path(g,directed=False,unweighted=True,indices=target,method="D")
            ways=[0]*len(labels)
            ways[target]=1
            for i in np.argsort(d):
                if i!=target and np.isfinite(d[i]):
                    ways[i]=sum(ways[j] for j in np.flatnonzero(g[i] & (d==d[i]-1)))
            routes[policy][cu]={s:dict(hops=int(d[i]) if np.isfinite(d[i]) else None,count=ways[i])
                                for i,s in enumerate(labels) if s not in CENTERS}
            assert np.isfinite(d[entry[valid]]).all()
            hops[valid,index]=d[entry[valid]]
            counts[valid,index]=np.array(ways)[entry[valid]]
        maps[policy]=(hops,counts)
    h,c=maps["allowed"]
    b,f=maps["barred"]
    assert np.all(b>=h) and np.all(f[b==h]<=c[b==h])
    def best(x):
        return ((x==x.min(axis=-1,keepdims=True))@np.array([1,2,4,8]))*valid
    winners=best(h)
    assert np.array_equal(winners,best(b))
    stats=dict(valid=int(valid.sum()),distinct=int(np.unique(entry[valid]).size),
               unique=[int((winners==i).sum()) for i in [1,2,4,8]],
               ties=int((valid&~np.isin(winners,[1,2,4,8])).sum()),
               tied_or_unique=[int(((winners&i)>0).sum()) for i in [1,2,4,8]],
               longer=(b>h).sum((0,1)).tolist(),fewer=((b==h)&(f<c)).sum((0,1)).tolist(),
               shifts={str(i):compare_shifts(entry,h,winners,i) for i in (1,2,3,5)})
    entries=np.array(labels+[None],object)[entry].tolist()
    data=dict(info=info,pivot_nm=pivot.tolist(),axis_nm=axis.tolist(),radius_nm=.35,cutoff_A=4.,
              entries=entries,routes=routes,stats=stats,centers=CENTERS)
    arrays=dict(source_row=rows,hops=h,count=c,barred_hops=b,barred_count=f,winner_bits=winners,axis_nm=axis)
    return data,arrays


def plot(arrays,folder):
    h=arrays["hops"]
    w=arrays["winner_bits"]
    fig,axs=plt.subplots(2,3,figsize=(10,6),layout="constrained",sharex=True,sharey=True)
    for i,ax in enumerate(axs.flat):
        kwargs=dict(origin="lower",extent=(-4.05,4.05,-4.05,4.05),interpolation="nearest")
        ax.set_facecolor("#ebeff2")
        if i<4:
            im=ax.imshow(np.ma.masked_less(h[:,:,i],0),cmap="viridis",vmin=1,vmax=h.max(),**kwargs)
            title=CENTERS[i].title()
        elif i==4:
            z=np.select([w==x for x in [1,2,4,8]],[1,2,3,4],default=5)
            cat=ax.imshow(np.ma.masked_where(w==0,z),cmap=ListedColormap(["#386cb0","#e88720","#00a88f","#ab589e","#414150"]),vmin=.5,vmax=5.5,**kwargs)
            title="Fewest hops"
        else:
            diff=(arrays["barred_count"]!=arrays["count"]).sum(-1)
            control=ax.imshow(np.ma.masked_where(w==0,diff),cmap="OrRd",vmin=0,vmax=4,**kwargs)
            title="Count changed without Cu transit"
        ax.set_title(title,fontsize=10)
        ax.set_xticks([-3,0,3])
        ax.set_yticks([-3,0,3])
    fig.colorbar(im,ax=axs[1,0],orientation="horizontal",label="Minimum hops")
    bar=fig.colorbar(cat,ax=axs[1,1],orientation="horizontal",ticks=range(1,6))
    bar.ax.set_xticklabels(["601","602","603","604","Tie"])
    fig.colorbar(control,ax=axs[1,2],orientation="horizontal",label="Targets affected",ticks=range(5))
    fig.supxlabel("x (nm)")
    fig.supylabel("y (nm)")
    fig.savefig(folder/"maps.pdf")
    fig.savefig(folder/"maps.svg")
    plt.close(fig)
    fig,axes=plt.subplots(1,3,figsize=(9,3.3),layout="constrained",sharey=True)
    for ax,step in zip(axes,(1,3,5)):
        padded=np.pad(w,step)
        side=len(w)
        peers=np.stack([padded[step+y:step+y+side,step+x:step+x+side]
                        for x,y in [(step,0),(-step,0),(0,step),(0,-step)]])
        known=(peers>0)&(w>0)
        changes=((peers!=w)&known).sum(0)
        assert changes.sum()==2*compare_shifts(arrays["source_row"],h,w,step)["winners"]
        image=ax.imshow(np.ma.masked_where(~known.all(0),changes),**kwargs,
                        cmap=ListedColormap(["#e4f4f0","#9dd8cc","#439f99","#226781","#142e45"]),
                        vmin=-.5,vmax=4.5)
        ax.set_title(f"Offset {step/10:.1f} nm")
        ax.set_xticks([-3,0,3])
        ax.set_yticks([-3,0,3])
        ax.set_facecolor("#f5f5f5")
    fig.colorbar(image,ax=axes,ticks=range(5),label="Changed directions")
    axes[0].set_ylabel("y (nm)")
    axes[1].set_xlabel("x (nm)")
    fig.savefig(folder/"shifts.pdf")
    fig.savefig(folder/"shifts.svg")
    plt.close(fig)


if __name__=="__main__":
    data,arrays=compute()
    out=Path("results/task_11G")
    fig=Path("figures/task_11G")
    for d in (out,fig):
        d.mkdir(parents=True,exist_ok=True)
    (out/"maps.json").write_text(json.dumps(data,allow_nan=False))
    np.savez_compressed(out/"maps.npz",**arrays)
    print(data["stats"])
    plot(arrays,fig)
