"""Scenario sensitivity of distributions over the same 16 copper target sets."""
from itertools import combinations
import numpy as np


def assess(mass):
    """Return common mass and TV diameter per fully observed position.

    Axes are scenario, position and target subset (including the empty set).
    The caller must align frames, positions, target identities and bit order.
    Only entire rows of NaNs mark missing observations.
    """
    raw = np.asarray(mass)
    if raw.dtype.kind not in "iuf" or raw.ndim != 3 or raw.shape[2] != 16 or not all(raw.shape):
        raise ValueError("Expected nonempty numeric (scenarios, positions, 16) array")
    p = raw.astype(float, copy=False)
    missing = np.isnan(p).all(axis=2)
    if (np.isinf(p).any() or (p < 0).any() or
            not np.allclose(p.sum(axis=2)[~missing], 1., rtol=0, atol=1e-12)):
        raise ValueError("Require normalized nonnegative rows or all NaN")
    valid = ~missing.any(axis=0)
    common = p.min(axis=0).sum(axis=1)
    diameter = np.zeros(p.shape[1])
    diameter[~valid] = np.nan
    for a, b in combinations(p, 2):
        np.maximum(diameter, .5*np.abs(a-b).sum(axis=1), out=diameter)
    return dict(valid=valid, common=common, diameter=diameter)


def axial_neighbors(grid):
    """Stack center and four axial offsets without wrapping at the edges."""
    if grid.ndim != 4 or grid.shape[-1] != 16 or grid.dtype.kind not in "iuf":
        raise ValueError("Expected numeric (scenarios, rows, columns, 16) array")
    _, h, w, _ = grid.shape
    padded = np.pad(grid.astype(float, copy=False), ((0,0),(1,1),(1,1),(0,0)),
                    constant_values=np.nan)
    return np.concatenate([padded[:,i:i+h,j:j+w] for i,j in
                           ((1,1),(0,1),(2,1),(1,0),(1,2))])
