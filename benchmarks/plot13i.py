"""Two synthetic inverse sets near and away from the maximum."""
import numpy as np
import matplotlib.pyplot as plt
from benchmarks.interval13i import branches

fig, axes = plt.subplots(1,2,figsize=(9,3.5),layout="constrained")
for ax,(lo,hi),domain in zip(axes,[(.4,.6),(.9999,1.00004)],[(.05,6.),(.72,.76)]):
    x = np.geomspace(*domain,2001)
    y = 1.96*x/(x*x+.48*x+.74**2)
    ax.plot(x,y,color="#64748b")
    ax.axhspan(lo,hi,color="#ffb04c",alpha=.22)
    ax.axvline(.74,ls=":",color="gray")
    pairs = branches(lo,hi)
    for k,c in (("small","#1569a5"),("large","#118258")):
        a,b = pairs[k]
        ax.axvspan(a,b,color=c,alpha=.22)
        ax.plot([],[],color=c,label=k)
    ax.set_xlabel("Unknown width (eV)")
    ax.set_xlim(domain)
    ax.ticklabel_format(axis="y",useOffset=False)
axes[0].set_xscale("log")
axes[0].legend(loc="upper right",fontsize=8)
axes[0].set_ylabel("Conductance / peak conductance")
for ext in ("pdf","svg"):
    fig.savefig("figures/task_13I/sets."+ext)
