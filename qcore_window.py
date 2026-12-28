"""Instrument-independent, directed rectangular STM acquisition windows."""
import numpy as np
from qcore_maps import load_map


def load_window(path, metadata, profile, **channels):
    """Widths in column,row order. Origin is the first sampled center."""
    def pair(name):
        value = np.asarray(profile.get(name))
        if value.shape != (2,) or value.dtype.kind not in "iuf" or not np.isfinite(value).all():
            raise ValueError(f"Require numeric pair: {name}")
        return value

    shape = pair("shape_rc")
    size = pair("size_nm")
    mode = profile.get("convention")
    if mode not in ("outer_edges", "first_to_last"):
        raise ValueError("Declare outer_edges or first_to_last")
    if shape.dtype.kind not in "iu" or np.any(shape <= (mode == "first_to_last")) or np.any(size <= 0):
        raise ValueError("Invalid window or sample count")
    pitch = size / (shape[::-1] - int(mode == "first_to_last"))
    col, row = pair("col_direction").astype(float), pair("row_direction").astype(float)
    basis = np.stack([col, row])
    if not np.allclose(basis @ basis.T, np.eye(2), atol=1e-9, rtol=0):
        raise ValueError("Require orthonormal directions for rectangular scans")
    fields = dict(origin_xy=pair("first_center_nm").tolist(), spatial_unit="nm",
                  column_step_xy=(pitch[0]*col).tolist(), row_step_xy=(pitch[1]*row).tolist(),
                  window_profile=profile)
    if fields.keys() & metadata.keys():
        raise ValueError("Conflicting calibration fields")
    result = load_map(path, {**metadata, **fields}, **channels)
    if result.values.shape != tuple(shape):
        raise ValueError("Sample shape does not match declared scan")
    return result
