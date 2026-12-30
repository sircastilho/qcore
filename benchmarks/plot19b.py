"""Plot angular errors and per-site axial cover for synthetic controls."""
from pathlib import Path
import json
import matplotlib.pyplot as plt
import numpy as np

data = json.loads(Path("results/task_19B/results.json").read_text())
out = Path("figures/task_19B")
out.mkdir(exist_ok=True,parents=True)
groups = data["groups"]
keys = [key for key in groups if not key.endswith("plus")]
models = list(data["models"])
plt.rcParams.update({"font.size":9,"svg.hashsalt":"task19b","pdf.fonttype":42})
for name in ("angles","cover"):
    angle = name=="angles"
    fig,ax = plt.subplots(figsize=(7,4 if angle else 2.55),layout="constrained")
    if angle:
        cols = keys+[k+"plus" for k in keys]
        a = np.array([[groups[k]["winners"][m]["deg"] for k in cols] for m in models])
        ax.axvline(5.5,color="#18293e",lw=2)
        labels = models
        title = "Angular error (°)          Original bank                 |            Generating rotation added"
    else:
        cols = ["A128plus","A128","A512","B128plus","B128","C128plus","C128"]
        sites = [groups[k]["winners"]["combined"]["copper"] for k in cols]
        a = np.array([[c["count"] for c in s] for s in sites]).T
        labels = [f'Cu row {c["source_row"]}' for c in sites[0]]
        title = "Nonmetal centers above each copper within a 0.35 nm radius"
    ax.imshow(a,aspect="auto",cmap="YlGnBu",vmin=0,vmax=180 if angle else 80)
    ax.set_xticks(range(len(cols)),[k.replace("plus","") if angle else k.replace("128plus"," true") for k in cols])
    ax.set_yticks(range(len(labels)),labels)
    ax.set_title(title,fontsize=10,pad=10)
    for (i,j),v in np.ndenumerate(a):
        ax.text(j,i,f"{v:.0f}",ha="center",va="center",color="white" if v>a.max()*.55 else "#102032")
    for ext in ["svg","pdf"]:
        fig.savefig(out/f"{name}.{ext}",metadata={"Date":None} if ext=="svg" else {"CreationDate":None})
    plt.close(fig)
    svg = out/f"{name}.svg"
    svg.write_text("".join(line.rstrip()+"\n" for line in svg.read_text().splitlines()))
