"""Geometric apex height over one atom, in nm. No current model."""
import numpy as np


def _numeric(value):
    value = np.asarray(value)
    if value.dtype.kind not in 'iuf':
        raise ValueError("Expected real numeric data")
    value = value.astype(float, copy=False)
    if not np.isfinite(value).all():
        raise ValueError("Expected finite inputs")
    return value


def _margin(radius, atom, d):
    """TwoSum residual recovers the sign of R + a - d at a rounded rim."""
    width = radius + atom
    v = width - radius
    residual = (radius - (width - v)) + (atom - v)
    return (width - d) + residual


def contact(rho, atom_radius, kind, radius=.35, angle=30.):
    """Maximize the upper atomic sphere minus the lower tip profile.

    rho and atom_radius broadcast and allow zero (point sites). radius is
    the positive disk or curvature radius, angle the cone half-angle from
    vertical in degrees. Validate both scalars even if unused. A finite
    tip that misses the projected atom returns minus infinity. Add the
    atom's own z coordinate before maximizing across the structure.
    """
    if not isinstance(kind, str) or kind not in ("flat","sphere","cone","rounded"):
        raise ValueError("Unknown tip shape")
    r, theta = _numeric(radius), _numeric(angle)
    if r.ndim or theta.ndim or r <= 0 or not 0 < theta < 90:
        raise ValueError("Expected radius > 0 and 0 < half-angle < 90 degrees")
    d, a = np.broadcast_arrays(_numeric(rho), _numeric(atom_radius))
    if np.any(d < 0) or np.any(a < 0):
        raise ValueError("Negative lateral separation or atomic radius")
    with np.errstate(over='raise', invalid='raise', divide='raise'):
        if kind == "flat":
            margin = _margin(r,a,d)
            height = np.sqrt(np.maximum(margin, 0))*np.sqrt(a+(d-r).clip(min=0))
            return np.where(margin < 0, -np.inf, np.where(d <= r, a, height))
        # Dilating the tip by the atom expands its cap while leaving the
        # center fixed. A sharp cone acquires a rounded cap of radius a.
        R = 0. if kind == "cone" else r
        width = R + a
        x = np.minimum(d, width)
        margin = _margin(R,a,d)
        root = np.sqrt(np.maximum(margin,0))*np.sqrt(width+x)
        # Rationalize sag to avoid cancellation near the axis.
        sag = x*np.divide(x, width+root, out=np.zeros_like(x), where=width>0)
        cap = np.where(x <= .5*width, a-sag, root-R)
        if kind == "sphere":
            return np.where(margin < 0, -np.inf, cap)
        rad = np.deg2rad(theta)
        c, s = np.cos(rad), np.sin(rad)
        join = width*c
        # Tangent line to the expanded cap at the common slope -cot(theta).
        flank = a-width*c*c/(1+s) - (d-join)*c/s
        return np.where(d <= join, cap, flank)
