"""Check angular and lateral diagnostics against analytic transformations."""
import numpy as np
import pytest
from benchmarks.stress11c import ROT, XYZ, make_map, raster, trial, error


def test_known_probe_error():
    origin = np.array([1.,2.])
    r = np.diag([-1.,-1.,1.]) @ ROT[1]
    out = error(dict(rotation=r,center_xy_nm=origin),origin)
    assert out["angle_deg"] == pytest.approx(180,abs=1e-5)
    y = -.12*np.cos(np.pi/6)-.35*.5
    assert out["probe_nm"] == pytest.approx(2*np.hypot(.18,y))


def test_crop_excludes_left_columns():
    image = raster(XYZ,ROT[1]).astype(float)
    result = trial(make_map(image),11,True,16)
    assert result["active"] == image[:,24:].sum() < image.sum()
    assert all(p["iou"]>=result["poses"][0]["iou"]-.05 for p in result["poses"])
