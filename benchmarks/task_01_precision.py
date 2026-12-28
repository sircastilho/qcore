"""Trace boundary decisions on identical inputs across numerical strategies."""
from fractions import Fraction
import json
import math

import numpy as np

from benchmarks.task_01_reference import Atom, partition

EPSILON = 1e-9


def compare(lower, upper, coordinate):
    """Compare two-cell interior ownership for a finite, in-bounds input."""
    if not all(map(math.isfinite, (lower, upper, coordinate))):
        raise ValueError("Finite coordinates and bounds are required.")
    if not lower < upper or not lower <= coordinate <= upper:
        raise ValueError("Expected a positive span and an in-bounds coordinate.")

    atom = Atom("probe", "residue", (coordinate, 0, 0))
    bounds = ((lower, upper), (0, 0), (0, 0))
    assigned = partition([atom], bounds, (2, 1, 1))
    exact = next(key[0] for key, values in assigned.items() if values)
    with np.errstate(over="ignore", invalid="ignore"):
        middle = float(np.linspace(lower, upper, 3)[1])
    width = (upper - lower) / 2
    quotient = (coordinate - lower) / width if math.isfinite(width) and width != 0 else None
    arithmetic = min(1, math.floor(quotient)) if quotient is not None and math.isfinite(quotient) else None
    modern = int(coordinate >= middle - EPSILON) if math.isfinite(middle) else None
    float_edge = int(coordinate >= middle) if math.isfinite(middle) else None
    # These alternatives illustrate their ownership shift. They are not proposed defaults.
    relative = int(coordinate >= middle - EPSILON * width) if math.isfinite(middle) else None
    one_ulp = int(coordinate >= math.nextafter(middle, -math.inf)) if math.isfinite(middle) else None
    return {
        "bounds": [lower, upper], "coordinate": coordinate,
        "represented_coordinate_hex": coordinate.hex(),
        "exact_midpoint": str((Fraction(lower) + Fraction(upper)) / 2),
        "represented_midpoint": middle if math.isfinite(middle) else None,
        "midpoint_ulp": math.ulp(middle) if math.isfinite(middle) else None,
        "exact_index": exact, "float_edge_index": float_edge, "float_arithmetic_index": arithmetic,
        "fixed_epsilon_index": modern, "relative_width_example_index": relative,
        "one_ulp_shift_example_index": one_ulp,
    }


def precision_cases():
    """Use deterministic, specified values and their binary64 representations."""
    translation = float(2**23)
    offset = 2.0**-29
    return {
        "left_neighbor": compare(0.0, 2.0, math.nextafter(1.0, 0.0)),
        "right_neighbor": compare(0.0, 2.0, math.nextafter(1.0, 2.0)),
        "arithmetic_cancellation": compare(-1.0, 1.0, math.nextafter(0.0, -math.inf)),
        "untranslated": compare(0.0, 2.0, 1.0 - offset),
        "translated": compare(translation, translation + 2, translation + 1 - offset),
        "unscaled": compare(0.0, 2.0, 0.99),
        "scaled_down": compare(0.0, 2e-8, 0.99e-8),
        "narrower_than_epsilon": compare(0.0, 2e-12, 0.0),
        "large_range": compare(-1e308, 1e308, 0.0),
    }


if __name__ == "__main__":
    print(json.dumps(precision_cases(), indent=2, allow_nan=False))
