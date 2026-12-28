"""Render the TASK 01B diagnostic studies as vector graphics."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from .task_01b_baseline import ROOT
from .task_01_figures import BLUE, GRAY, GREEN, ORANGE, RED


def _read(name):
    return json.loads((ROOT / "results" / name).read_text(encoding="utf-8"))


def render_figures():
    """Generate figures from the preserved baseline and evaluated TASK 01B data."""
    baseline = _read("task_01_validation.json")
    production = _read("task_01b_production.json")
    occupancy = _read("task_01b_occupancy.json")
    folder = ROOT / "figures" / "task_01b"
    folder.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({"font.size": 10, "axes.spines.top": False,
                         "axes.spines.right": False, "svg.fonttype": "none",
                         "pdf.fonttype": 42, "svg.hashsalt": "qcore-task-01b"})
    paths = []

    def save(fig, title, key):
        fig.suptitle(title, fontsize=16, fontweight="bold", color="#142c45")
        path = folder / key
        fig.savefig(path.with_suffix(".svg"), metadata={"Date": None})
        fig.savefig(path.with_suffix(".pdf"), metadata={"CreationDate": None})
        plt.close(fig)
        paths.append(path)

    def assignment(record):
        return {member: index[0] for index, members in record for member in members}

    fig, axes = plt.subplots(2, 1, figsize=(8.8, 6.2), layout="constrained")
    ax = axes[0]
    ax.set_title("A   Boundary ownership around the internal face x = 0", loc="left")
    data = baseline["cases"]["boundary_nextafter"]["qcore"]["exclusive"]["cell_members"]
    old_owners = assignment(data)
    new_owners = assignment(production["cases"]["boundary_nextafter"]["geometric_memberships"])
    probe_ids = (2, 3, 4, 5, 6)
    positions = np.arange(len(probe_ids))
    ax.scatter(positions - 0.08, [old_owners[i] for i in probe_ids], label="Prior ε rule",
               marker="x", s=65, color=ORANGE)
    ax.scatter(positions + 0.08, [new_owners[i] for i in probe_ids],
               label="Corrected and exact reference", s=46, color=BLUE)
    ax.axvline(3, color=GRAY, linewidth=1, linestyle=":")
    ax.set(xticks=positions, xticklabels=["−2ε", "−ε", "nextafter(0, −∞)", "0",
                                         "nextafter(0, +∞)"],
           yticks=[0, 1], yticklabels=["Left", "Right"], ylim=(-0.2, 1.3))
    ax.legend(frameon=False, loc="center left")
    ax = axes[1]
    ax.set_title("B   Membership counts per atom in finite extreme span [-1e308, 1e308]",
                 loc="left")
    records = (baseline["cases"]["large_span"]["qcore"]["exclusive"]["cell_members"],
               production["cases"]["large_span"]["geometric_memberships"])
    for series, label, color, delta in zip(records, ("Prior", "Corrected"), (RED, BLUE),
                                         (-0.18, 0.18), strict=True):
        tallies = [sum(member == i for _, group in series for member in group) for i in (1, 2, 3)]
        ax.bar(np.arange(3) + delta, tallies, 0.30, color=color, label=label)
        if not any(tallies):
            ax.scatter(np.arange(3) + delta, [0] * 3, color=color, marker="x", clip_on=False)
    ax.set(xticks=range(3), xticklabels=["Global minimum", "Interior", "Global maximum"],
           yticks=[0, 1], ylabel="Assignments", ylim=(0, 1.44))
    ax.legend(frameon=False, ncols=2, loc="upper left")
    save(fig, "Production boundary ownership and conservation", "01_geometry")

    fig, axes = plt.subplots(2, 1, figsize=(8.8, 5.8), layout="constrained")
    ax = axes[0]
    ax.set_title("A   Singleton in requested 2 × 3 × 4 zero-span grid", loc="left")
    occupancy_by_slot = [len(members) for _, members in
                         production["cases"]["single_atom"]["geometric_memberships"]]
    slots = np.arange(len(occupancy_by_slot))
    ax.scatter(slots, occupancy_by_slot, c=[BLUE if n else GRAY for n in occupancy_by_slot])
    ax.set(xticks=[0, 11, 23], xticklabels=["(0, 0, 0)", "(0, 2, 3)", "(1, 2, 3)"],
           ylabel="Atoms", yticks=[0, 1], ylim=(-0.17, 1.38))
    ax.text(22.7, 1.19, "Final slot owns the atom", ha="right", color=BLUE)
    ax = axes[1]
    ax.set_title("B   Clean two-cell residue selection · five unique atoms", loc="left")
    chemical = production["cases"]["clean_residue_overlap"]
    geo = [len(x[1]) for x in chemical["geometric_memberships"]]
    exp = [len(x[1]) for x in chemical["expanded_memberships"]]
    ax.bar(np.arange(2) - 0.17, geo, 0.30, label="Exclusive geometric", color=BLUE)
    ax.bar(np.arange(2) + 0.17, exp, 0.30, label="Whole-residue", color=GREEN)
    ax.set(xticks=[0, 1], xticklabels=["Cell (0, 0, 0)", "Cell (1, 0, 0)"],
           ylabel="Atom associations", yticks=range(5), ylim=(0, 5.2))
    ax.legend(frameon=False, ncols=2, loc="upper left")
    ax.text(1.1, 4.1, "F = 1.4   J = 0.4", ha="right", color=GREEN)
    save(fig, "Preserved grid cardinality and chemical completeness", "02_residue_degeneracy")

    fig, axes = plt.subplots(2, 1, figsize=(8.8, 6.5), layout="constrained")
    ax = axes[0]
    ax.set_title("A   Covered 0.75 Å cube at h = 0.5 Å", loc="left")
    prior = occupancy["baseline_reconstruction"]["reported_fraction"]
    candidate = occupancy["cases"]["covering_baseline_cube"]["samples"][0]["union_fraction"]
    ax.bar([0, 1], [prior, candidate], 0.53, color=[RED, GREEN])
    ax.axhline(1, color=GRAY, linestyle=":", label="Analytic physical union")
    ax.set(xticks=[0, 1], xticklabels=["Production legacy", "Clipped candidate"],
           ylabel="Union fraction", yticks=[0, 1, 2], ylim=(0, 2.7))
    ax.legend(frameon=False, loc="upper right")
    ax = axes[1]
    ax.set_title("B   Candidate convergence against analytic union volumes", loc="left")
    for name, label, color in (("overlap", "Overlap", BLUE), ("planar_cap", "Planar cap", ORANGE),
                               ("contained", "Contained", GREEN), ("disjoint", "Disjoint", GRAY)):
        samples = occupancy["cases"][name]["samples"]
        ax.loglog([r["spacing"] for r in samples], [r["union_absolute_error"] for r in samples],
                  "o-", markersize=4, label=label, color=color)
    ax.invert_xaxis()
    ax.set(xlabel="Voxel spacing h (Å)  (finer to the right)", ylabel="Absolute error (Å³)")
    ax.legend(frameon=False, ncols=2)
    save(fig, "Candidate occupancy integration · pending production approval", "03_occupancy")

    fig, axes = plt.subplots(2, 2, figsize=(9.2, 6.7), layout="constrained")
    rows = production["performance"]
    x = np.arange(len(rows))
    for col, phase in enumerate(("geometry", "expansion_given_memberships")):
        for row, metric in enumerate(("median_seconds", "tracemalloc_peak_bytes")):
            ax = axes[row, col]
            for method, label, color in (("baseline", "Baseline", GRAY),
                                         ("production", "Production", BLUE),
                                         ("rational_reference", "Exact reference", ORANGE)):
                values = [r[phase][method][metric] * (1e3 if row == 0 else 1 / 1024)
                          for r in rows]
                ax.semilogy(x, values, "o-", label=label, color=color)
            ax.set(xticks=x, xticklabels=[f"{r['atoms']:,}\n{r['cells']:,} cells" for r in rows],
                   ylabel="Median ms" if row == 0 else "Peak traced KiB")
            if row == 0:
                ax.set_title("Grid build and geometric assignment" if col == 0
                             else "Expansion from existing membership")
    axes[0, 0].legend(frameon=False, fontsize=8)
    save(fig, "Deterministic synthetic workload performance", "04_performance")
    return paths


if __name__ == "__main__":
    render_figures()
