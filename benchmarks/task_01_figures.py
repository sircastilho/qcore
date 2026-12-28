"""Render synthetic TASK 01 diagnostics in SVG and PDF."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

BLUE = "#17669c"
GREEN = "#217547"
ORANGE = "#b55212"
RED = "#b22d3e"
GRAY = "#666c76"
PALE = "#e9edf2"


def axes_grid(rows, columns, title):
    fig, axes = plt.subplots(rows, columns, figsize=(9.0, 2.45 * rows + 0.6),
                             layout="constrained", squeeze=False)
    fig.suptitle(title, fontsize=16, fontweight="bold", color="#142c45")
    return fig, axes.flat


def render_figures(directory):
    """Return the base paths of three figures, with both vector formats saved."""
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({"font.size": 10, "axes.spines.top": False,
                         "axes.spines.right": False, "svg.fonttype": "none",
                         "pdf.fonttype": 42, "svg.hashsalt": "qcore-task-01"})
    paths = []

    def save(fig, name):
        path = directory / name
        for extension in (".svg", ".pdf"):
            metadata = {"Date": None} if extension == ".svg" else {"CreationDate": None}
            fig.savefig(path.with_suffix(extension), metadata=metadata)
        plt.close(fig)
        paths.append(path)

    fig, panels = axes_grid(3, 1, "Synthetic boundary ownership")
    for ax, title in zip(panels, (
        "A   Proposed intervals · internal face belongs to the right cell",
        "B   Alpha legacy · internal face belongs to both cells",
        "C   Primary and Studio · internal transition shifts to 1 − ε",
    ), strict=True):
        ax.set_title(title, loc="left", fontsize=11, color="#142c45")
        ax.set(ylim=(-0.5, 1.6), yticks=[0, 1], yticklabels=["Left", "Right"])
        ax.spines[["left", "bottom"]].set_visible(False)
        ax.axvline(1, color=GRAY, linestyle=":", linewidth=1.2)
        if title.startswith("C"):
            ax.set(xlim=(0.999999998, 1.000000002),
                   xticks=[1 - 1e-9, 1], xticklabels=["1 − ε", "1"])
            bounds = [1 - 2e-9, 1 - 1e-9, 1 + 2e-9]
            ax.axvspan(1 - 1e-9, 1, color=ORANGE, alpha=0.19)
        else:
            ax.set(xlim=(-0.06, 2.06), xticks=[0, 1, 2])
            bounds = [0, 1, 2]
        for row, (lo, hi) in enumerate(zip(bounds[:-1], bounds[1:])):
            ax.plot([lo, hi], [row, row], color=BLUE, linewidth=2.5)
            if title.startswith("C"):
                edge = hi if row == 0 else lo
                ax.scatter(edge, row, zorder=4, s=65, edgecolor=ORANGE,
                           facecolor="white" if row == 0 else ORANGE)
            else:
                for side, point in enumerate((lo, hi)):
                    inclusive = row == 1 or side == 0 or title.startswith("B")
                    color = RED if title.startswith("B") and point == 1 else BLUE
                    ax.scatter(point, row, zorder=4, s=65, edgecolor=color,
                               facecolor=color if inclusive else "white")
    save(fig, "01_boundary_ownership")

    fig, panels = axes_grid(3, 1, "Conservation, numerical sensitivity and zero span")
    ax = next(panels)
    ax.set_title("A   Exclusive assignment for x = 0, 0.5, 1, 1.5, 2", loc="left")
    ids = np.arange(5)
    ax.bar(ids - 0.18, np.ones(5), 0.34, color=BLUE, label="Proposed")
    ax.bar(ids + 0.18, [1, 1, 2, 1, 1], 0.34,
           color=[GRAY, GRAY, RED, GRAY, GRAY], label="Alpha multiplicity")
    ax.set(xticks=ids, xticklabels=["0", "0.5", "1", "1.5", "2"],
           yticks=[0, 1, 2], ylabel="Cell memberships")
    ax.legend(frameon=False, loc="upper left")

    ax = next(panels)
    ax.set_title("B   Adjacent representable values around x = 1", loc="left")
    samples = np.array([np.nextafter(1.0, 0.0), 1.0, np.nextafter(1.0, 2.0)])
    positions = (samples - 1.0) / np.spacing(1.0)
    ax.scatter(positions, [0, 1, 1], color=BLUE, marker="o", label="Proposed", s=60)
    ax.scatter(positions, [1.09] * 3, color=ORANGE, marker="x",
               label="Primary and Studio", s=60)
    ax.set(xlim=(-0.8, 1.3), ylim=(-0.25, 1.4), yticks=[0, 1],
           yticklabels=["Left", "Right"], xlabel="Offset divided by spacing(1)")
    ax.legend(frameon=False, loc="center right")

    ax = next(panels)
    ax.set_title("C   Zero-span axis requested with three slots", loc="left")
    ax.barh([0, 1], [3, 1], color=PALE, height=0.55)
    ax.barh(0, 1, left=2, color=BLUE, height=0.55)
    ax.barh(1, 1, color=BLUE, height=0.55)
    for x in [1, 2]:
        ax.vlines(x, -0.28, 0.28, color=GRAY, linewidth=1)
    ax.set(xlim=(0, 3.1), xticks=[0.5, 1.5, 2.5],
           xticklabels=["0", "1", "2"], yticks=[0, 1],
           yticklabels=["Preserve slots", "Collapse"],
           xlabel="Index slots, each with physical width zero")
    ax.text(1.1, 1, "Reject policy reports a validation error.", va="center", color=GRAY)
    save(fig, "02_conservation_and_precision")

    fig, panels = axes_grid(2, 1, "Whole-residue selection preserves the selected residue")
    xvalues = [0.2, 0.7, 1.25, 2.2]
    for ax, expanded in zip(panels, (False, True), strict=True):
        ax.set_title("B   Expansion from cell 1 includes the full spanning residue"
                     if expanded else "A   Exclusive geometric membership", loc="left")
        for index in range(3):
            ax.axvspan(index, index + 1, color=(GREEN if expanded else BLUE),
                       alpha=0.12 if index == 1 else 0.04)
        for face in range(4):
            ax.axvline(face, color=GRAY, linewidth=0.8)
        ax.plot(xvalues[1:], [0.3] * 3, color=GRAY, linewidth=1.4, linestyle=":")
        ax.scatter(xvalues, [0.3] * 4, s=67,
                   color=[GRAY, GREEN, GREEN, GREEN] if expanded else [BLUE] * 4, zorder=3)
        for x, label in zip(xvalues, ("S1", "R1", "R2", "R3"), strict=True):
            ax.text(x, 0.39, label, ha="center")
        ax.set(xlim=(0, 3), ylim=(0, 0.75), yticks=[], xticks=[0.5, 1.5, 2.5],
               xticklabels=["Cell 0", "Cell 1", "Cell 2"])
        if expanded:
            ax.annotate("", xy=(0.7, 0.14), xytext=(2.2, 0.14),
                        arrowprops={"arrowstyle": "<->", "color": GREEN})
            ax.text(1.45, 0.03, "Expanded extent", ha="center", color=GREEN)
        else:
            ax.text(1.5, 0.05, "Cells 1 and 2 each expand to {R1, R2, R3}; J = 1.",
                    ha="center", color=GRAY)
    save(fig, "03_residue_selection")
    return paths


if __name__ == "__main__":
    render_figures(Path(__file__).resolve().parents[1] / "figures" / "task_01")
