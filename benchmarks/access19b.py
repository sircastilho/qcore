"""Task 19B. Upper axial cover in one selected protein–metal pose."""
import numpy as np
from qcore_identity import METALS


def cover(atoms, xyz):
    """Count nonmetal centers strictly above each Cu in a closed 0.35 nm disk.

    Rows follow input Cu order. Coordinates are transformed nm with +z up.
    Highest gap is the largest positive z difference among counted centers,
    or None for an empty cap. This point diagnostic omits radii, probe shape
    and other metals. It implies neither physical access nor electron transfer.
    """
    points = np.asarray(xyz, dtype=float)
    if points.shape != (len(atoms), 3) or not np.isfinite(points).all():
        raise ValueError("Expected one finite xyz triplet in nm per atom")
    elements = [a.tipo_atomo.strip().upper() for a in atoms]
    if not all(elements):
        raise ValueError("Missing element in selected structure")
    nonmetal = np.array([e not in METALS for e in elements], dtype=bool)
    result = []
    for i, element in enumerate(elements):
        if element != "CU":
            continue
        x, y, z = (points[nonmetal] - points[i]).T
        above = z[(z > 0) & (np.hypot(x, y) <= 0.35)]
        result.append(dict(source_row=int(atoms[i].source_row), count=int(above.size),
                           highest_gap_nm=float(above.max()) if above.size else None))
    return result
