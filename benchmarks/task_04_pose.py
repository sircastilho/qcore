"""Isolated TASK 04 pose reference. No application or viewer state is changed."""
from copy import copy
from dataclasses import asdict, dataclass
import json
from math import cos, sin, radians, remainder, isfinite
from numbers import Real

import numpy as np


CONVENTION = "qcore.pose.reference.v1/right-handed/active/RzRyRx/degree/angstrom/translation-last"


def _points(points):
    array = np.asarray(points)
    if (array.shape[-1:] != (3,) or array.dtype.kind not in "fiu"
            or not np.isfinite(array).all()):
        raise ValueError("Expected finite real coordinates of shape (..., 3).")
    return array.astype(float, copy=False)


def _rotation(axis, angle):
    # Exact signed permutations for quarter turns avoid artificial face shifts.
    reduced = remainder(angle, 360)
    if reduced % 90 == 0:
        c, s = ((1, 0), (0, 1), (-1, 0), (0, -1))[int(reduced / 90)]
    else:
        c, s = cos(radians(reduced)), sin(radians(reduced))
    i, j = (axis + 1) % 3, (axis + 2) % 3
    matrix = np.eye(3)
    matrix[i, i], matrix[i, j] = c, -s
    matrix[j, i], matrix[j, j] = s, c
    return matrix


@dataclass(frozen=True)
class Pose:
    """Active similarity p' = pivot + scale R (p - pivot) + translation.

    Angles are extrinsic x, y, z in degrees. Only unit scale preserves
    molecular distances. Arrays store points as rows for batch operations.
    """

    angles: tuple = (0., 0., 0.)
    pivot: tuple = (0., 0., 0.)
    scale: float = 1.
    translation: tuple = (0., 0., 0.)

    def __post_init__(self):
        for field in ("angles", "pivot", "translation"):
            values = _points(getattr(self, field))
            if values.ndim != 1:
                raise ValueError(f"{field} requires one triple.")
            object.__setattr__(self, field, tuple(map(float, values)))
        if (not isinstance(self.scale, Real) or isinstance(self.scale, bool)
                or not isfinite(self.scale) or self.scale <= 0):
            raise ValueError("Scale must be positive and finite.")
        object.__setattr__(self, "scale", float(self.scale))

    @property
    def rotation(self):
        x, y, z = self.angles
        return _rotation(2, z) @ _rotation(1, y) @ _rotation(0, x)

    def forward(self, points):
        with np.errstate(over="raise", invalid="raise"):
            if self.scale == 1 and np.array_equal(self.rotation, np.eye(3)):
                return _points(points) + self.translation
            return ((_points(points) - self.pivot) @ self.rotation.T
                    * self.scale + self.pivot + self.translation)

    def inverse(self, points):
        with np.errstate(over="raise", invalid="raise"):
            if self.scale == 1 and np.array_equal(self.rotation, np.eye(3)):
                return _points(points) - self.translation
            centered = _points(points) - self.translation - self.pivot
            return (centered / self.scale) @ self.rotation + self.pivot

    def transform_atoms(self, atoms):
        """Shallow copies retain original provenance. Treat shared metadata as immutable."""
        result = [copy(atom) for atom in atoms]
        if result:
            xyz = self.forward([(a.x, a.y, a.z) for a in result])
            record = self.to_json()
            for atom, point in zip(result, xyz):
                atom.pose_history += (record,)
                atom.x, atom.y, atom.z = map(float, point)
        return result

    def to_json(self):
        return json.dumps({"convention": CONVENTION, **asdict(self)},
                          allow_nan=False, sort_keys=True)

    @classmethod
    def from_json(cls, text):
        data = json.loads(text)
        if (not isinstance(data, dict) or data.pop("convention", None) != CONVENTION
                or set(data) != {"angles", "pivot", "scale", "translation"}):
            raise ValueError("Unknown convention or incomplete pose metadata.")
        return cls(**data)


def project(points, plane="xy"):
    """Orthographic component selection in the supplied frame, without screen flips."""
    if plane not in ("xy", "xz", "yz"):
        raise ValueError("Choose xy, xz or yz.")
    return _points(points)[..., ["xyz".index(axis) for axis in plane]]
