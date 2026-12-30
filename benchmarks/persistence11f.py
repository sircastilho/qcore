"""Exact shortest-route plateaus for nested, contact-only graphs."""
from functools import cache
from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from benchmarks.cutoff11e import restrict, STARTS, PDB, selection, build_graph, shortest_summary


def intervals(radii, measure):
    """Find maximal constant (hops, multiplicity) runs including the final sample."""
    @cache
    def at(i):
        return measure(radii[i])
    def visit(i,j):
        a,b = at(i),at(j)
        if (a["hops"],a["count"]) == (b["hops"],b["count"]):
            return [i]
        if j == i+1:
            return [i,j]
        m = (i+j)//2
        left,right = visit(i,m),visit(m,j)
        return left + right[1:]
    starts = visit(0,len(radii)-1)
    return [dict(lo=radii[i],hi=radii[j],closed=k==len(starts)-1,**at(i))
            for k,(i,j) in enumerate(zip(starts,starts[1:]+[len(radii)-1]))]


def run():
    atoms,info = selection(PDB,scope="protein-metals")
    assert info["sha256"]=="bcb739d4124313fc95b68163e91b044ef8089352d53f95ed5d4a1a90edd8790a"
    graph=build_graph(atoms,cutoff=5.)
    labels=[n["label"] for n in graph["nodes"]]
    target=labels.index("A:CU601:CU")
    radii=sorted({3.5,5.}|{e["witnesses"]["contact"]["distance"] for e in graph["edges"]
                             if "contact" in e["tags"] and e["witnesses"]["contact"]["distance"]>=3.5})
    rows={}
    for name in STARTS:
        start=labels.index("A:"+name)
        def measure(r):
            s=shortest_summary(restrict(graph,r),start,target)
            return dict(hops=s["hops"],count=s["count"],shared=[labels[i] for i in s["obligatory"]])
        rows[name]=intervals(radii,measure)
        for r in (3.5,3.9,4.,4.1,4.5,5.):
            segment,=[p for p in rows[name] if p["lo"]<=r and (r<p["hi"] or p["closed"] and r==p["hi"])]
            assert all(segment[k]==v for k,v in measure(r).items())
            if r==4:
                print(name,len(rows[name]),segment,flush=True)
    out=Path("results/task_11F")
    out.mkdir(parents=True,exist_ok=True)
    (out/"persistence.json").write_text(json.dumps(dict(info=info,events=len(radii),rows=rows),indent=2))
    fig,axes=plt.subplots(2,1,figsize=(9,5),layout="constrained",sharex=True)
    for ax,field in zip(axes,["hops","count"]):
        vmax=max(v[field] for a in rows.values() for v in a)
        scale=vmax if field=="hops" else np.log10(vmax)
        for i,segments in enumerate(rows.values()):
            for p in segments:
                value=p[field] if field=="hops" else np.log10(p[field])
                ax.broken_barh([(p["lo"],p["hi"]-p["lo"])],(i-.45,.9),
                               facecolors=plt.cm.viridis(value/scale))
        fig.colorbar(plt.cm.ScalarMappable(norm=matplotlib.colors.Normalize(0,vmax if field=="hops" else np.log10(vmax)),cmap="viridis"),ax=ax,label="Hops" if field=="hops" else "log₁₀ routes")
        ax.set_yticks(range(len(rows)),rows,fontsize=8)
        ax.invert_yaxis()
        ax.axvline(4,color="white",ls="--",lw=1)
        ax.set_xlim(3.5,5)
    axes[-1].set_xlabel("Contact cutoff (Å)")
    figdir=Path("figures/task_11F")
    figdir.mkdir(parents=True,exist_ok=True)
    fig.savefig(figdir/"persistence.pdf")
    plt.close(fig)


if __name__=="__main__":
    run()
