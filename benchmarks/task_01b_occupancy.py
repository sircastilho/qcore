"""Analytic volume references and a clipped, unapproved occupancy candidate.

The candidate integrates over a single geometric cell, never over an expanded
residue selection. The radii supplied by each fixture are explicit positive
scalars. This module is not imported by the production applications.
"""

from dataclasses import asdict, dataclass
import json
import math
from pathlib import Path

import numpy as np


@dataclass(frozen=True)
class Sphere:
    center: tuple[float, float, float]
    radius: float


@dataclass(frozen=True)
class VolumeResult:
    cell_volume: float
    union_volume: float
    additive_volume: float
    union_fraction: float | None
    voxel_count: int


@dataclass(frozen=True)
class AnalyticCase:
    bounds: tuple[tuple[float, float], ...]
    spheres: tuple[Sphere, ...]
    union_volume: float
    additive_volume: float
    derivation: str


def sphere_volume(radius):
    """Return the exact geometric formula, evaluated in floating point."""
    return 4 * math.pi * radius**3 / 3


def cap_volume(radius, height):
    """Volume of a cap of height h cut by a plane in a sphere of radius r."""
    if not 0 <= height <= 2 * radius:
        raise ValueError("Cap height must lie between zero and the diameter.")
    return math.pi * height**2 * (radius - height / 3)


def equal_sphere_overlap(radius, distance):
    """Intersection volume from two congruent caps across the midplane."""
    if radius <= 0 or distance < 0:
        raise ValueError("Expected a positive radius and nonnegative separation.")
    return 2 * cap_volume(radius, max(radius - distance / 2, 0.0))


def analytic_cases():
    """Closed-form independent benchmarks for box-sphere intersections."""
    centered = ((-2.0, 2.0),) * 3
    unit_sphere = Sphere((0.0, 0.0, 0.0), 1.0)
    volume = sphere_volume(1.0)
    cap = cap_volume(1.0, 0.5)
    original_cube = ((0.0, 0.75),) * 3
    cube_volume = 0.75**3
    overlapping = (Sphere((-0.5, 0.0, 0.0), 1.0),
                   Sphere((0.5, 0.0, 0.0), 1.0))
    disjoint = (Sphere((-1.0, 0.0, 0.0), 0.6),
                Sphere((1.0, 0.0, 0.0), 0.8))
    disjoint_volume = sum(sphere_volume(s.radius) for s in disjoint)
    return {
        "empty": AnalyticCase(centered, (), 0.0, 0.0, "An empty union has zero measure."),
        "contained": AnalyticCase(centered, (unit_sphere,), volume, volume,
                                  "The cell contains the complete unit sphere."),
        "covering_baseline_cube": AnalyticCase(
            original_cube, (Sphere((0.375, 0.375, 0.375), 1.7),), cube_volume, cube_volume,
            "All corners of the 0.75-side cube lie inside the radius-1.7 sphere."),
        "planar_cap": AnalyticCase(((0.5, 1.7), (-1.3, 1.4), (-1.2, 1.6)), (unit_sphere,), cap, cap,
                                   "The plane x=0.5 leaves a cap of height 0.5. Other faces do not clip it."),
        "overlap": AnalyticCase(centered, overlapping, 2 * volume - equal_sphere_overlap(1.0, 1.0),
                                2 * volume, "Subtract the common lens, equivalent to two height-0.5 caps."),
        "disjoint": AnalyticCase(centered, disjoint, disjoint_volume, disjoint_volume,
                                 "Center separation exceeds the sum of radii, and both spheres fit."),
        "noninteger_spacing": AnalyticCase(((0.0, 0.83), (0.0, 1.07), (0.0, 0.93)),
                                            (Sphere((0.4, 0.5, 0.45), 0.36),),
                                            sphere_volume(0.36), sphere_volume(0.36),
                                            "A radius-0.36 sphere fits inside every box face."),
        "zero_volume": AnalyticCase(((0.0, 0.0), (-1.0, 1.0), (-1.0, 1.0)), (unit_sphere,),
                                    0.0, 0.0, "Three-dimensional measure is zero. Fraction is undefined."),
    }


def _axis_voxels(lower, upper, spacing):
    """Return local centers and weights; truncate the final interval to the cell."""
    span = upper - lower
    count = max(1, math.ceil(span / spacing))
    edges = np.arange(count, dtype=float) * spacing
    edges = np.append(edges[edges < span], span)
    widths = np.diff(edges)
    return edges[:-1] + widths / 2, widths / span


def estimate(bounds, spheres, spacing):
    """Estimate sphere-union and additive intersection volume by clipped midpoints.

    Use Cartesian products of one-dimensional intervals cut at cell faces.
    Each clipped midpoint represents only the volume inside that cell.
    Evaluate one z-plane at a time. The sampled in-sphere multiplicity is
    accumulated separately from coverage of at least one sphere.
    """
    spacing = float(spacing)
    if not math.isfinite(spacing) or spacing <= 0:
        raise ValueError("Voxel spacing must be finite and positive.")
    bounds = tuple(tuple(map(float, axis)) for axis in bounds)
    if len(bounds) != 3 or any(len(axis) != 2 for axis in bounds):
        raise ValueError("Expected three lower/upper pairs.")
    if any(not math.isfinite(lower) or not math.isfinite(upper) or lower > upper
           for lower, upper in bounds):
        raise ValueError("Bounds must be finite and ordered.")
    spheres = tuple(spheres)
    for sphere in spheres:
        if (len(sphere.center) != 3 or not all(map(math.isfinite, sphere.center))
                or not math.isfinite(sphere.radius) or sphere.radius <= 0):
            raise ValueError("Spheres require a finite three-dimensional center and positive finite radius.")

    spans = tuple(upper - lower for lower, upper in bounds)
    if 0 in spans:
        return VolumeResult(0.0, 0.0, 0.0, None, 0)
    cell_volume = math.prod(spans)
    if not math.isfinite(cell_volume) or cell_volume <= 0:
        raise ValueError("Positive cell volume must be representable by a finite nonzero float.")
    if any(not math.isfinite(span / spacing) for span in spans):
        raise ValueError("Requested voxel count exceeds the representable range.")

    (xs, xw), (ys, yw), (zs, zw) = (_axis_voxels(lower, upper, spacing)
                                     for lower, upper in bounds)
    weights = xw[:, None] * yw[None, :]
    plane_distances = []
    with np.errstate(over="ignore"):
        for sphere in spheres:
            cx, cy, cz = (value - lower for value, (lower, _) in zip(sphere.center, bounds))
            radius = sphere.radius
            plane_distances.append((((xs[:, None] - cx) / radius)**2
                                    + ((ys[None, :] - cy) / radius)**2, cz, radius))

    covered_weights = []
    uncovered_weights = []
    additive_weights = []
    with np.errstate(over="ignore"):
        for z, zweight in zip(zs, zw):
            cover_count = np.zeros(weights.shape, dtype=np.int64)
            for plane, relative_center, radius in plane_distances:
                z_distance = np.float64(z - relative_center) / radius
                cover_count += plane + z_distance**2 <= 1.0
            mask = cover_count > 0
            covered_weights.append(float(zweight * weights[mask].sum()))
            uncovered_weights.append(float(zweight * weights[~mask].sum()))
            additive_weights.append(float(zweight * (weights * cover_count).sum()))

    # Normalize represented partition weights together to remove reduction roundoff.
    # Complementary sums establish a bounded fraction before restoration of units.
    covered = math.fsum(covered_weights)
    total = covered + math.fsum(uncovered_weights)
    fraction = covered / total
    additive_fraction = math.fsum(additive_weights) / total
    return VolumeResult(cell_volume, fraction * cell_volume, additive_fraction * cell_volume,
                        fraction, len(xs) * len(ys) * len(zs))


SPACINGS = (0.5, 0.25, 0.125, 0.0625, 0.03125, 0.015625, 0.0078125)


def evaluate():
    """Compare each numerical estimate with independent closed-form values."""
    rows = {}
    for name, case in analytic_cases().items():
        cell_volume = math.prod(upper - lower for lower, upper in case.bounds)
        analytic = {"union_volume": case.union_volume, "additive_volume": case.additive_volume,
                    "union_fraction": case.union_volume / cell_volume if cell_volume else None}
        samples = []
        for spacing in SPACINGS:
            result = estimate(case.bounds, case.spheres, spacing)
            samples.append({"spacing": spacing, **asdict(result),
                            "union_absolute_error": abs(result.union_volume - case.union_volume),
                            "additive_absolute_error": abs(result.additive_volume - case.additive_volume)})
        rows[name] = {"bounds": case.bounds, "spheres": [asdict(s) for s in case.spheres],
                      "derivation": case.derivation, "analytic": analytic, "samples": samples}

    cube = analytic_cases()["covering_baseline_cube"]
    widths = [upper - lower for lower, upper in cube.bounds]
    legacy_count = math.prod(math.ceil(span / SPACINGS[0]) for span in widths)
    legacy_volume = legacy_count * SPACINGS[0]**3
    return {
        "units": {"coordinate": "angstrom", "volume": "angstrom cubed"},
        "candidate_status": "Synthetic validation only. Pending production approval.",
        "baseline_reconstruction": {
            "case": "covering_baseline_cube",
            "spacing": SPACINGS[0],
            "credited_voxels": legacy_count,
            "occupied_volume": legacy_volume,
            "cell_volume": cube.union_volume,
            "reported_fraction": legacy_volume / cube.union_volume,
        },
        "cases": rows,
    }


if __name__ == "__main__":
    root = Path(__file__).resolve().parents[1]
    output = root / "results" / "task_01b_occupancy.json"
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(evaluate(), indent=2, allow_nan=False) + "\n")
    print(f"Wrote {output.relative_to(root)}")
