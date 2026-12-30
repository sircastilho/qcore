"""Calibrated rigid footprint search. Returned alternatives are not probabilities."""
from dataclasses import asdict
from hashlib import sha256
from numbers import Integral, Real

import numpy as np
from scipy.signal import fftconvolve
from scipy.spatial import ConvexHull, QhullError
from scipy.spatial.transform import Rotation

from qcore_surface import score


def _number(value):
    if isinstance(value, bool) or not isinstance(value, Real) or not np.isfinite(value):
        raise ValueError("Expected a finite real number")
    return float(value)


def _array(value):
    a = np.asarray(value)
    if a.dtype.kind not in 'iuf' or not np.isfinite(a).all():
        raise ValueError("Expected finite real coordinates")
    return a.astype(float)


def _mask(value, shape):
    a = np.asarray(value)
    if a.dtype.kind != 'b' or a.shape != shape:
        raise ValueError("Expected a matching Boolean mask")
    return a


def _digest(a):
    return sha256(np.ascontiguousarray(a).tobytes()).hexdigest()


def transform(xyz_nm, pivot_nm, pose):
    """Apply the candidate to the same selected atom universe in original order."""
    xyz, pivot = _array(xyz_nm), _array(pivot_nm)
    if not isinstance(pose, dict):
        raise ValueError("Expected a pose record")
    rotation = _array(pose.get("rotation"))
    center = _array(pose.get("center_xy_nm"))
    if (xyz.ndim != 2 or xyz.shape[1] != 3 or not len(xyz)
            or pivot.shape != (3,) or center.shape != (2,) or rotation.shape != (3, 3)
            or not np.allclose(rotation @ rotation.T, np.eye(3), atol=1e-10, rtol=0)
            or not np.isclose(np.linalg.det(rotation), 1, atol=1e-10, rtol=0)):
        raise ValueError("Expected N by 3 sites, 3D pivot, 2D centre and proper rotation")
    with np.errstate(over="ignore", invalid="ignore"):
        moved = (xyz - pivot) @ rotation.T
        moved[:, :2] += center
        moved[:, 2] -= moved[:, 2].min()
    if not np.isfinite(moved).all():
        raise ValueError("Pose transform outside finite coordinate range")
    return moved


def _footprint(xy, basis, radius, shape):
    """Full raster on integer row/column offsets, including the circular rim."""
    # Convex support, including point and line projections of synthetic controls.
    scale = max(np.abs(xy).max(), np.abs(basis).max(), radius)
    eps = 64 * np.finfo(float).eps * scale
    inv = np.linalg.inv(basis)
    offsets = xy @ inv.T
    extent = np.abs(offsets).max(axis=0) + (radius + eps)*np.linalg.norm(inv, axis=1)
    if not np.isfinite(extent).all() or np.prod(np.array(shape)+2*np.ceil(extent)) > 8e6:
        raise ValueError("Raster exceeds search budget. Check units or resample explicitly.")
    half = np.ceil(extent).astype(int)
    rr, cc = np.ogrid[-half[0]:half[0]+1, -half[1]:half[1]+1]
    pts = (rr[..., None]*basis[:, 0]+cc[..., None]*basis[:, 1]).reshape(-1, 2)
    inside = np.zeros(len(pts), dtype=bool)
    try:
        hull = ConvexHull(xy)
    except QhullError:
        axis = np.ptp(xy, axis=0).argmax()
        ends = xy[[xy[:, axis].argmin(), xy[:, axis].argmax()]]
        dx, dy = ends[1]-ends[0]
        if np.abs(dx*(xy[:,1]-ends[0,1])-dy*(xy[:,0]-ends[0,0])).max() > eps*scale:
            raise ValueError("Ill-conditioned planar projection")
        segments = [ends]
    else:
        inside[:] = True
        for a, b, c in hull.equations:
            inside &= a*pts[:, 0]+b*pts[:, 1]+c <= eps
        segments = xy[hull.simplices] if radius else ()
    for start, stop in segments:
        d = stop-start
        u = pts-start
        if d@d:
            frac = np.clip((u[:, 0]*d[0]+u[:, 1]*d[1])/(d@d), 0, 1)
            u -= frac[:, None]*d
        inside |= np.hypot(u[:, 0], u[:, 1]) <= radius+eps
    return inside.reshape(tuple(2*half+1)), half


def _visibility(active, roi, valid, target):
    """Count distinct foreground centres per 4-connected boundary type."""
    from scipy.ndimage import binary_dilation
    edge = np.zeros_like(active)
    edge[[0,-1],:] = True
    edge[:,[0,-1]] = True
    flags = dict(foreground_at_scan_edge=int((active & edge).sum()),
                 foreground_at_roi=int((active & binary_dilation(~roi)).sum()),
                 foreground_at_invalid=int((active & binary_dilation(~valid)).sum()))
    return dict(**flags, possible_truncation=any(flags.values()),
                positive_outside_region=int((target & valid & ~roi).sum()))


def threshold_mask(values, threshold):
    shape = values.shape
    threshold = _number(threshold)
    # NumPy can narrow a Python scalar to the channel dtype. Keep
    # binary64 threshold semantics without rounding wide integer samples.
    if values.dtype.kind in "iu":
        bounds = np.iinfo(values.dtype)
        if threshold > int(bounds.max):
            target = np.zeros(shape, bool)
        elif threshold <= int(bounds.min):
            target = np.ones(shape, bool)
        else:
            target = values >= int(np.ceil(threshold))
    else:
        target = values >= np.float64(threshold)
    return target


def search(source, xyz_nm, *, target=None, threshold=None, roi=None, rotations=None,
           samples=128, seed=11, tolerance=.05, broadening_nm=0., surface=None,
           areas=None, hydrophobic=None, charges=None, weights=(1., 1., 1.), refine=False):
    """Find translations within absolute IoU tolerance of the best sampled pose.

    Pass either a binary target or an inclusive lower threshold in channel units.
    ROI and validity restrict target positives. Unsupported model area, even beyond
    the image, remains in the denominator. A positive overlap is required.
    The centroid samples integer pixel centres. Broadening is a geometric radius
    in nm, not an inferred instrument transfer function. Surface scores annotate
    retained alternatives only and never change geometric ordering.
    """
    xyz = _array(xyz_nm)
    if xyz.ndim != 2 or xyz.shape[1] != 3 or not len(xyz):
        raise ValueError("Expected a nonempty N by 3 coordinate array in nm")
    unit = source.metadata["spatial_unit"]
    if unit not in ("nm", "angstrom"):
        raise ValueError("A calibrated physical map is required")
    factor = 1. if unit == "nm" else .1
    m = source.metadata
    basis = np.array([m["row_step_xy"], m["column_step_xy"]], float).T*factor
    radius, tol = _number(broadening_nm), _number(tolerance)
    if not 0 <= tol <= 1 or radius < 0:
        raise ValueError("IoU tolerance must lie in [0,1] and radius must be nonnegative")
    shape = source.values.shape
    roi = np.ones(shape, bool) if roi is None else _mask(roi, shape)
    if (target is None) == (threshold is None):
        raise ValueError("Supply exactly one target mask or threshold")
    if target is None:
        target = threshold_mask(source.values, threshold)
    target = _mask(target, shape)
    active = target & source.valid & roi
    count = int(active.sum())
    if not count:
        raise ValueError("No valid target pixels in the region")
    generated = rotations is None
    if generated:
        if any(isinstance(v, bool) or not isinstance(v, Integral) for v in (samples, seed)) or samples < 1:
            raise ValueError("Positive integer sample count and integer seed required")
        rotations = np.eye(3)[None]
        if samples > 1:
            random = Rotation.random(samples-1, random_state=int(seed)).as_matrix()
            rotations = np.concatenate([rotations, random])
    rotations = _array(rotations)
    if (rotations.ndim != 3 or rotations.shape[1:] != (3, 3) or not len(rotations)
            or not np.allclose(rotations @ rotations.transpose(0, 2, 1), np.eye(3), atol=1e-10, rtol=0)
            or not np.allclose(np.linalg.det(rotations), 1, atol=1e-10, rtol=0)):
        raise ValueError("Expected M proper rotation matrices")
    pivot = xyz.mean(axis=0)
    centered = xyz-pivot
    best, retained, peaks = 0., [], []
    if type(refine) is not bool:
        raise ValueError("Expected Boolean refinement flag")
    initial_count = len(rotations)
    steps = (15., 8., 4., 2., 1.) if refine else ()

    def evaluate(i, rotation):
        nonlocal best, retained
        mask, half = _footprint(centered @ rotation[:2].T, basis, radius, shape)
        n = int(mask.sum())
        if not n:
            peaks.append(None)
            return
        hits = np.rint(fftconvolve(active.astype(float), mask[::-1, ::-1].astype(float)))
        iou = hits/(count+n-hits)
        peak = float(iou.max())
        peaks.append(peak)
        if peak > best:
            best = peak
            retained = [r for r in retained if r[0] >= best-tol]
        if peak >= best-tol:
            indices = np.argwhere((hits > 0) & (iou >= best-tol))
            if len(indices)+len(retained) > 250000:
                raise ValueError("Too many candidates. Reduce tolerance or search size.")
            retained.extend((float(iou[r,c]), i, int(r-half[0]), int(c-half[1]), n)
                            for r,c in indices)

    for i, rotation in enumerate(rotations):
        evaluate(i, rotation)
    # Keep the entire initial pool. Perturb distinct high-scoring rotations
    # in laboratory coordinates, reoptimizing integer translation each time.
    seen = {r.round(12).tobytes() for r in rotations}
    for step in steps:
        ranked = sorted((i for i,p in enumerate(peaks) if p is not None),
                        key=lambda i: (-peaks[i], i))[:12]
        offsets = np.concatenate((np.eye(3), -np.eye(3))) * np.deg2rad(step)
        new = []
        for i in ranked:
            for r in Rotation.from_rotvec(offsets).as_matrix() @ rotations[i]:
                key = r.round(12).tobytes()
                if key not in seen:
                    seen.add(key)
                    evaluate(len(peaks), r)
                    new.append(r)
        if new:
            rotations = np.concatenate((rotations, new))
    if not retained:
        raise ValueError("No sampled footprint overlaps target. Check pixel pitch and radius.")
    # A large scan origin may collapse adjacent physical centres into
    # one float. Reject coordinates that no longer identify the same pixel.
    poses = []
    ordered = sorted(retained, key=lambda x: (-x[0], *x[1:]))
    indices = np.array([(r,c) for _,_,r,c,_ in ordered])
    centers = source.xy(indices)*factor
    if (not np.isfinite(centers).all() or
            not np.array_equal(np.rint(source.rc(centers/factor)), indices)):
        raise ValueError("Cannot resolve pixel centres at this origin and pitch")
    for (j, i, r, c, size), center in zip(ordered, centers):
        pose = dict(rotation_index=i, rotation=rotations[i].tolist(), center_rc=[r,c],
                    center_xy_nm=center.tolist(), iou=j,
                    footprint_pixels=size, surface=None)
        if surface is not None:
            pose["surface"] = score(transform(xyz, pivot, pose), areas, hydrophobic, charges,
                                    surface, iou=j, weights=weights)
        poses.append(pose)
    # Differences from the winning pose measure spread, not absolute error.
    ids = sorted({p["rotation_index"] for p in poses})
    reference = rotations[poses[0]["rotation_index"]]
    angles = Rotation.from_matrix(rotations[ids] @ reference.T).magnitude()
    spread = dict(rotation_indices=len(ids), shifts=len(set(map(tuple,indices))),
                  max_rotation_deg=float(np.rad2deg(angles.max())),
                  max_center_shift_nm=float(np.linalg.norm(centers-centers[0],axis=1).max()))
    return dict(visibility=_visibility(active, roi, source.valid, target), spread=spread,
                initial_count=initial_count, refinement_degrees=list(steps), poses=poses, best_iou=best, pivot_nm=pivot.tolist(), rotation_peaks=peaks,
                rotations=rotations.tolist(), seed=int(seed) if generated else None,
                tolerance=tol, broadening_nm=radius, threshold=threshold, active_pixels=count,
                source_sha256=source.sha256, calibration=m, shape=list(shape),
                xyz_nm_sha256=_digest(xyz.astype('<f8')), target_sha256=_digest(target),
                roi_sha256=_digest(roi), validity_sha256=_digest(source.valid),
                model="projected convex hull plus disk; full support IoU; minimum site z=0",
                surface_parameters=None if surface is None else dict(
                    surface=asdict(surface), weights=_array(weights).tolist(),
                    areas_sha256=_digest(_array(areas)), hydrophobic_sha256=_digest(_array(hydrophobic)),
                    charges_sha256=_digest(_array(charges))))
