"""Synthetic feasible pairs with common and separate multipliers."""
import numpy as np
import matplotlib.pyplot as plt
from benchmarks.gain13k import CASES

fig, axes = plt.subplots(1,2,figsize=(8.5,3.6),layout="constrained")
for ax,name in zip(axes,("overlap","peak")):
    a,b,(lo,hi) = CASES[name]
    start,end = min(a,b)*lo-.04,min(1,b*hi)+.04
    ax.fill_between([a*lo,min(a*hi,1)],b*lo,min(1,b*hi),color="#dce8f4",label="Separate gains")
    ax.plot([start,end],[start,end],"--",color="#555555",label="Equal signals")
    g = np.array([lo,min(hi,1/max(a,b))])
    ax.plot(a*g,b*g,"o-",color="#00796b",lw=2,label="Shared gain")
    ax.set(xlim=(start,end),ylim=(start,end),xlabel="Normalized signal A",
           ylabel="Normalized signal B",aspect="equal")
    ax.set_title(f"A = {a:g}, B = {b:g}",fontsize=10)
axes[0].legend(loc="lower right",fontsize=7)
for ext in ("pdf","svg"):
    fig.savefig("figures/task_13K/gains."+ext)
