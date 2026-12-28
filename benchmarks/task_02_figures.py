"""Synthetic molecular identity and export traceability diagnostics."""
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

from .task_01b_baseline import ROOT
from .task_01_figures import BLUE, GREEN, ORANGE, RED, GRAY


def render():
    folder = ROOT / "figures/task_02"
    evidence = json.loads((ROOT / "results/task_02_identity.json").read_text())
    record = evidence["corrected"]["pdb"]
    plt.rcParams.update({"svg.fonttype": "none", "svg.hashsalt": "qcore-task-02", "pdf.fonttype": 42})
    fig, axes = plt.subplots(3, 1, figsize=(9, 8), layout="constrained")
    fig.suptitle("Synthetic molecular identity validation", fontsize=16, fontweight="bold")
    ax = axes[0]
    ax.set_title("A   Structural keys and selected-universe traceability", loc="left")
    ax.set(xlim=(0, 10), ylim=(0, 1))
    ax.axis("off")
    boxes = (
        (0.1, 2.15, "Source + model", "Select one model", BLUE),
        (2.65, 2.30, "Residue identity", "Chain, hetero, seq., insertion", BLUE),
        (5.32, 2.03, "Atom identity", "Site + selected alternate", GREEN),
        (7.72, 2.17, "Scoped output", "Viewer ID or export row", GRAY),
    )
    for x, width, label, detail, color in boxes:
        ax.add_patch(FancyBboxPatch((x, 0.27), width, 0.48, boxstyle="round,pad=0.06",
                                    facecolor="#f3f6f9", edgecolor=color))
        ax.text(x + width / 2, 0.57, label, ha="center", color=color, weight="bold")
        ax.text(x + width / 2, 0.40, detail, ha="center", fontsize=8)
    for first, second in zip(boxes[:-1], boxes[1:]):
        ax.annotate("", xy=(second[0] - .08, .51), xytext=(first[0] + first[1] + .08, .51),
                    arrowprops={"arrowstyle": "->", "color": GRAY})

    ax = axes[1]
    ax.set_title("B   Crossed occupancies in the synthetic GLY residue", loc="left")
    ax.set(xlim=(-0.15, 2.2), ylim=(-0.4, 1.45), xticks=[0, 1],
           xticklabels=["CA", "C"], yticks=[0, 1],
           yticklabels=["Coherent production", "Legacy per-site choice"])
    ax.scatter([0, 1], [1, 1], c=[ORANGE, RED], s=110)
    ax.scatter([0, 1], [0, 0], c=GREEN, s=110)
    for x, y, label in ((0, 1, "A"), (1, 1, "B"), (0, 0, "A"), (1, 0, "A")):
        ax.text(x + .1, y, label, va="center")
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.text(1.25, .45, "Blank common sites are retained.\nOther model and alternate rows\nstay outside expansion.",
            color=GRAY, fontsize=9)

    ax = axes[2]
    ax.set_title("C   Exclusive geometry and intentional residue expansion", loc="left")
    ax.bar([-.17, .83], record["geometric_counts"], .32, color=BLUE, label="Exclusive geometry")
    ax.bar([.17, 1.17], record["expanded_counts"], .32, color=GREEN, label="Complete selected residues")
    ax.set(xlim=(-.5, 2.05), ylim=(0, 11), xticks=[0, 1], xticklabels=["Left cell", "Right cell"],
           ylabel="Atom associations")
    ax.legend(frameon=False, loc="upper right", fontsize=8)
    ax.text(1.39, 3.3, "12 unique atoms\n15 expanded associations", fontsize=9, color=GREEN)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    path = folder / "identity_trace"
    fig.savefig(path.with_suffix(".svg"), metadata={"Date": None})
    fig.savefig(path.with_suffix(".pdf"), metadata={"CreationDate": None})
    plt.close(fig)
    return [path, folder / "occupancy_accuracy_cost"]


if __name__ == "__main__":
    render()
