"""Resource-bounded adaptive occupancy validation, isolated from production."""

from dataclasses import asdict, dataclass
from heapq import heappop, heappush
from itertools import count, product
import json
import math
from pathlib import Path
from time import perf_counter

import numpy as np
from scipy.spatial import cKDTree

from .task_01b_occupancy import Sphere, analytic_cases, equal_sphere_overlap, sphere_volume

ROOT = Path(__file__).resolve().parents[1]
OCTANTS = tuple(product((False, True), repeat=3))
GUARD = 64 * np.finfo(float).eps


@dataclass(frozen=True)
class Estimate:
    cell_volume: float
    union_volume: float
    union_fraction: float | None
    union_lower: float
    union_upper: float
    additive_volume: float
    additive_lower: float
    additive_upper: float
    candidate_spheres: int
    boxes: int
    sphere_box_checks: int
    stop_reason: str


@dataclass(frozen=True)
class Box:
    lower: np.ndarray
    upper: np.ndarray
    candidates: np.ndarray
    full: int
    midpoint: int
    volume: float

    @property
    def partial(self):
        return len(self.candidates)

    @property
    def union_uncertainty(self):
        return self.volume if not self.full and self.partial else 0.0


def integrate(bounds, spheres, *, absolute_tolerance=0.01, relative_tolerance=0.02,
              max_boxes=4097, max_checks=250_000):
    """Estimate clipped union/additive volumes and report spatial uncertainty.

    The union target must be met against both sides of the midpoint bracket.
    The additive bracket is reported independently and does not drive stopping.
    Budgets count represented boxes and sphere/subbox classifications; they
    do not bound indexing overhead or memory for the original atom universe.
    """
    bounds = np.asarray(bounds, dtype=float)
    if bounds.shape != (3, 2) or not np.isfinite(bounds).all():
        raise ValueError("Provide three finite lower/upper bound pairs.")
    if np.any(bounds[:, 0] > bounds[:, 1]):
        raise ValueError("Cell bounds must be ordered.")
    if not all(math.isfinite(x) and x >= 0 for x in (absolute_tolerance, relative_tolerance)):
        raise ValueError("Tolerances must be finite and nonnegative.")
    if any(type(x) is not int or x < 1 for x in (max_boxes, max_checks)):
        raise ValueError("Budgets must be positive integers.")
    spheres = tuple(spheres)
    centers = np.array([sphere.center for sphere in spheres], dtype=float).reshape(-1, 3)
    radii = np.array([sphere.radius for sphere in spheres], dtype=float)
    if (len(centers) != len(radii) or not np.isfinite(centers).all()
            or not np.isfinite(radii).all() or (radii <= 0).any()):
        raise ValueError("Spheres require finite three-dimensional centers and positive finite radii.")
    lower, upper = bounds.T
    spans = upper - lower
    if not np.isfinite(spans).all():
        raise ValueError("All cell spans must be representable.")
    volume = float(math.prod(spans))
    if np.any(spans == 0):
        return Estimate(0, 0, None, 0, 0, 0, 0, 0, 0, 0, 0, "zero_volume")
    if not math.isfinite(volume) or volume <= 0:
        raise ValueError("Positive cell volume must be representable.")

    # An L-infinity enclosing ball finds every sphere whose AABB can intersect
    # the cell. An exact-shape distance test then removes false positives.
    if len(spheres):
        midpoint = lower + spans / 2
        reach = float(max(np.maximum(midpoint - lower, upper - midpoint)) + radii.max())
        if math.isfinite(reach):
            candidates = np.asarray(cKDTree(centers).query_ball_point(
                midpoint, math.nextafter(reach * (1 + GUARD), math.inf), p=math.inf),
                dtype=int)
        else:
            candidates = np.arange(len(spheres))
    else:
        candidates = np.empty(0, dtype=int)
    if len(candidates) > max_checks:
        raise ValueError("The initial candidate query exceeds the sphere-check budget.")

    def classify(lo, hi, indices, inherited):
        selected_centers = centers[indices]
        widths = hi - lo
        center = lo + widths / 2
        with np.errstate(over="ignore", under="ignore"):
            near = np.maximum(np.maximum(lo - selected_centers, selected_centers - hi), 0.0)
            far = np.maximum(np.abs(lo - selected_centers), np.abs(hi - selected_centers))
            minimum = np.square(near / radii[indices, None]).sum(axis=1)
            maximum = np.square(far / radii[indices, None]).sum(axis=1)
            fully_inside = maximum < 1 - GUARD
            uncertain = (minimum <= 1 + GUARD) & ~fully_inside
            full = inherited + int(fully_inside.sum())
            remaining = indices[uncertain]
            center_distance = (center - centers[remaining]) / radii[remaining, None]
            sample = full + int((np.square(center_distance).sum(axis=1) <= 1).sum())
        return Box(lo, hi, remaining, full, sample, math.prod(widths))

    initial = classify(lower, upper, candidates, 0)
    checks = len(candidates)
    boxes = 1
    leaves = {}
    queue = []
    counter = count()

    def insert(box):
        key = next(counter)
        leaves[key] = box
        if box.partial:
            # Once union is classified, additive uncertainty remains useful.
            heappush(queue, (-box.union_uncertainty, -box.partial * box.volume, key))

    insert(initial)
    uncertainty = initial.union_uncertainty
    covered = initial.volume if initial.full else 0.0
    reason = "classified"
    while queue:
        _, _, key = queue[0]
        box = leaves[key]
        if uncertainty <= absolute_tolerance + relative_tolerance * max(covered, 0):
            reason = "union_tolerance"
            break
        if boxes + 8 > max_boxes or checks + 8 * box.partial > max_checks:
            reason = "resource_limit"
            break
        midpoint = box.lower + (box.upper - box.lower) / 2
        if np.any(midpoint <= box.lower) or np.any(midpoint >= box.upper):
            reason = "coordinate_resolution"
            break
        heappop(queue)
        del leaves[key]
        uncertainty -= box.union_uncertainty
        for octant in OCTANTS:
            lo = np.where(octant, midpoint, box.lower)
            hi = np.where(octant, box.upper, midpoint)
            child = classify(lo, hi, box.candidates, box.full)
            uncertainty += child.union_uncertainty
            if child.full and not box.full:
                covered += child.volume
            insert(child)
        boxes += 8
        checks += 8 * box.partial

    # Integrate complementary weights from the represented disjoint leaves.
    # Shared normalization preserves positive-cell physical bounds by construction.
    denominator = math.fsum(box.volume for box in leaves.values())
    fraction = math.fsum(box.volume for box in leaves.values() if box.midpoint) / denominator
    def weighted(values):
        return math.fsum(values) / denominator * volume

    return Estimate(
        volume, fraction * volume, fraction,
        weighted(box.volume for box in leaves.values() if box.full),
        weighted(box.volume for box in leaves.values() if box.full or box.partial),
        weighted(box.volume * box.midpoint for box in leaves.values()),
        weighted(box.volume * box.full for box in leaves.values()),
        weighted(box.volume * (box.full + box.partial) for box in leaves.values()),
        len(candidates), boxes, checks, reason,
    )


def workloads():
    """Independent analytic workloads with a cell-exterior sphere filter load."""
    rows = {name: (case.bounds, case.spheres, case.union_volume, case.additive_volume)
            for name, case in analytic_cases().items()}
    for count_per_axis in (3, 5):
        spacing = 3.0
        radius = 0.85
        separation = 1.1
        molecules = tuple(
            Sphere((spacing * (i + 0.5) + dx, spacing * (j + 0.5), spacing * (k + 0.5)), radius)
            for i, j, k in product(range(count_per_axis), repeat=3)
            for dx in (-separation / 2, separation / 2)
        )
        # These synthetic source atoms occur beyond the study cell and cannot intersect it.
        exterior = tuple(Sphere((-20.0 - x, 0.0, 0.0), radius) for x in range(256))
        additive = len(molecules) * sphere_volume(radius)
        union = additive - (len(molecules) // 2) * equal_sphere_overlap(radius, separation)
        rows[f"synthetic_dimers_{len(molecules)}"] = (
            ((0.0, spacing * count_per_axis),) * 3, molecules + exterior, union, additive,
        )
    return rows


def evaluate():
    """Record absolute and relative error against closed forms over fixed budgets."""
    results = {}
    for name, (bounds, spheres, expected_union, expected_additive) in workloads().items():
        samples = []
        for budget in (513, 2049, 8193):
            options = {"absolute_tolerance": 0.01, "relative_tolerance": 0.02,
                       "max_boxes": budget, "max_checks": 250_000}
            start = perf_counter()
            result = integrate(bounds, spheres, **options)
            elapsed = perf_counter() - start
            union_error = abs(result.union_volume - expected_union)
            additive_error = abs(result.additive_volume - expected_additive)
            samples.append({**options, **asdict(result), "seconds": elapsed,
                            "union_absolute_error": union_error,
                            "union_relative_error": union_error / expected_union if expected_union else None,
                            "additive_absolute_error": additive_error,
                            "additive_relative_error": additive_error / expected_additive if expected_additive else None,
                            "union_bracket_contains_reference": result.union_lower - 1e-12 <= expected_union <= result.union_upper + 1e-12})
        results[name] = {"bounds": bounds, "source_spheres": len(spheres),
                         "analytic_union": expected_union, "analytic_additive": expected_additive,
                         "spheres": [asdict(sphere) for sphere in spheres], "samples": samples}
    return {"status": "Candidate evaluation; separate approval is required for production.",
            "units": {"volume": "Å³", "time": "s"}, "cases": results}


def render_figure(result):
    """Export the candidate's actual accuracy and residual bracket versus cost."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({"svg.hashsalt": "qcore-task-02", "pdf.fonttype": 42})
    folder = ROOT / "figures" / "task_02"
    folder.mkdir(parents=True, exist_ok=True)
    figure, axes = plt.subplots(1, 2, figsize=(9.5, 3.6), layout="constrained")
    for name, label, color in (
        ("planar_cap", "Planar cap", "#258968"),
        ("overlap", "Overlapping spheres", "#17669c"),
        ("synthetic_dimers_54", "54 spheres", "#b55212"),
        ("synthetic_dimers_250", "250 spheres", "#7b4f86"),
    ):
        case = result["cases"][name]
        samples = case["samples"]
        effort = [row["sphere_box_checks"] for row in samples]
        axes[0].loglog(effort, [row["union_relative_error"] for row in samples], "o-",
                       color=color, label=label)
        axes[1].loglog(effort, [(row["union_upper"] - row["union_lower"]) / case["analytic_union"]
                              for row in samples], "o-", color=color)
    for ax, label in zip(axes, ("Observed relative volume error", "Relative bracket width"), strict=True):
        ax.set(xlabel="Sphere–box classifications", ylabel=label)
        ax.grid(alpha=0.22)
    axes[0].legend(frameon=False)
    figure.suptitle("Synthetic validation of the bounded occupancy candidate")
    path = folder / "occupancy_accuracy_cost"
    figure.savefig(path.with_suffix(".svg"), metadata={"Date": None})
    figure.savefig(path.with_suffix(".pdf"), metadata={"CreationDate": None})
    plt.close(figure)
    return path


if __name__ == "__main__":
    result = evaluate()
    (ROOT / "results" / "task_02_occupancy.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    render_figure(result)
