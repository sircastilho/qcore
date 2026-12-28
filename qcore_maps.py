"""Read-only two-dimensional scalar maps with explicit pixel-center calibration."""
from dataclasses import dataclass
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import numpy as np


def _pairs(value):
    array = np.asarray(value)
    if array.shape[-1:] != (2,) or array.dtype.kind not in "fiu" or not np.isfinite(array).all():
        raise ValueError("Expected finite numeric coordinate pairs.")
    return array.astype(float)


@dataclass(frozen=True)
class SpatialMap:
    values: np.ndarray
    valid: np.ndarray
    sha256: str
    _metadata: str
    _origin: np.ndarray
    _matrix: np.ndarray

    @property
    def metadata(self):
        return json.loads(self._metadata)

    @property
    def area_per_pixel(self):
        return abs(float(np.linalg.det(self._matrix)))

    def xy(self, rc):
        """Convert continuous row,column indices to x,y in the declared unit."""
        return self._origin + _pairs(rc)[..., ::-1] @ self._matrix.T

    def rc(self, xy):
        """Return fractional row,column, without clipping or rounding."""
        return ((_pairs(xy) - self._origin) @ np.linalg.inv(self._matrix).T)[..., ::-1]

    def summary(self):
        v = self.values[self.valid]
        return {"count": int(v.size), "mean": float(v.mean(dtype=float)) if v.size else None,
                "unit": self.metadata["unit"], "excluded": int(self.values.size-v.size)}

    def locate_in(self, other, rc):
        """Transfer centers between maps with an explicitly shared calibrated frame."""
        a, b = self.metadata, other.metadata
        if not a.get("frame_id") or a["frame_id"] != b.get("frame_id"):
            raise ValueError("Common frame_id required.")
        u, v = a["spatial_unit"], b["spatial_unit"]
        if "px" in (u,v) and (u != v or self.sha256 != other.sha256 or any(
                a[k] != b[k] for k in ("channel","acquisition_id","origin_xy",
                                       "column_step_xy","row_step_xy"))):
            raise ValueError("Pixel-only frames cannot establish physical alignment.")
        scale = {"angstrom": 1., "nm": 10., "px": 1.}
        return other.rc(self.xy(rc)*(scale[u]/scale[v]))


def load_map(path, metadata, *, key=None, mask_key=None):
    """Import a numeric CSV (no header) or a named NPZ channel. True means valid."""
    if not isinstance(metadata, dict):
        raise ValueError("Supply map metadata as a dictionary.")
    m = dict(metadata)
    for field in ("acquisition_id","observable","unit","stage","spatial_unit"):
        if not isinstance(m.get(field),str) or not m[field].strip():
            raise ValueError(f"Missing {field}.")
    if "frame_id" in m and (not isinstance(m["frame_id"],str) or not m["frame_id"].strip()):
        raise ValueError("Invalid frame_id.")
    if m["stage"] not in ("raw","processed","interpolated","synthetic"):
        raise ValueError("Unknown processing stage.")
    if m["spatial_unit"] not in ("angstrom","nm","px"):
        raise ValueError("Unsupported spatial unit.")
    history = m.get("history")
    if (not isinstance(history,list) or any(not isinstance(x,str) or not x.strip() for x in history)
            or (not history and m["stage"] in ("processed","interpolated"))):
        raise ValueError("Supply processing history, including operations for derived maps.")
    if m["stage"] == "raw" and history:
        raise ValueError("Processed samples cannot be marked raw.")
    origin, col, row = [_pairs(m.get(k)) for k in ("origin_xy","column_step_xy","row_step_xy")]
    if any(v.shape != (2,) for v in (origin,col,row)):
        raise ValueError("Each calibration field requires one pair.")
    matrix = np.column_stack([col,row])
    det = float(np.linalg.det(matrix))
    if not np.isfinite(det) or not det or np.linalg.cond(matrix) >= 1/np.sqrt(np.finfo(float).eps):
        raise ValueError("Singular or poorly conditioned pixel calibration.")
    path = Path(path)
    raw = path.read_bytes()
    digest = sha256(raw).hexdigest()
    if m.get("sha256",digest) != digest:
        raise ValueError("Map checksum mismatch.")
    mask = None
    if path.suffix.lower() == ".csv":
        if key is not None or mask_key is not None:
            raise ValueError("CSV accepts a single channel without mask keys.")
        values = np.loadtxt(BytesIO(raw), delimiter=",", ndmin=2, comments=None)
    elif path.suffix.lower() == ".npz":
        with np.load(BytesIO(raw),allow_pickle=False) as data:
            if not isinstance(key,str) or key not in data.files or (mask_key is not None and mask_key not in data.files):
                raise ValueError("Missing channel or mask key.")
            values = data[key]
            if mask_key is not None:
                mask = data[mask_key]
    else:
        raise ValueError("Expected CSV or NPZ.")
    if values.ndim != 2 or not values.size or values.dtype.kind not in "biuf":
        raise ValueError("Expected a nonempty two-dimensional numeric channel.")
    for field, actual in (("channel",key), ("mask",mask_key), ("shape",list(values.shape))):
        if field in m and m[field] != actual:
            raise ValueError(f"Declared {field} conflicts with selected map")
    valid = np.isfinite(values)
    if mask is not None:
        if mask.shape != values.shape or mask.dtype.kind != "b":
            raise ValueError("Expected a matching boolean mask.")
        valid &= mask
    m.update(sha256=digest, channel=key, mask=mask_key, shape=list(values.shape),
             source_name=path.name, signed_pixel_area=det, origin_xy=origin.tolist(),
             column_step_xy=col.tolist(),row_step_xy=row.tolist())
    for arr in (values, valid, origin, matrix):
        arr.setflags(write=False)
    return SpatialMap(values,valid,digest,json.dumps(m,allow_nan=False),origin,matrix)
