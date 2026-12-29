"""Regression checks for threshold and calibration precision."""
import numpy as np
import pytest
from qcore_maps import load_map
from qcore_orientation import search


def source(tmp_path, origin=0., dtype=np.float32):
    path = tmp_path / "map.npz"
    np.savez(path, signal=np.array([[1., 2.]], dtype=dtype))
    return load_map(path, dict(origin_xy=[origin,0], column_step_xy=[1,0], row_step_xy=[0,1],
                   spatial_unit="nm", history=[], stage="synthetic",
                   acquisition_id="precision", observable="height", unit="nm"), key="signal")


@pytest.mark.parametrize("dtype", [np.float16, np.float32, np.float64])
def test_binary64_threshold_is_not_rounded_down_to_map_precision(tmp_path, dtype):
    result = search(source(tmp_path,dtype=dtype), [[0.,0.,0.]], samples=1,
                    threshold=float(np.nextafter(1., 2.)))
    assert result["active_pixels"] == 1
    assert result["poses"][0]["center_rc"] == [0, 1]


def test_reject_collapsed_adjacent_centers(tmp_path):
    with pytest.raises(ValueError, match="pixel"):
        search(source(tmp_path, 1e18), [[0.,0.,0.]], samples=1, threshold=2)


def test_preserve_wide_integer_sample_order(tmp_path):
    src = source(tmp_path, dtype=np.uint64)
    path = tmp_path / "wide.npz"
    np.savez(path, signal=np.array([[2**54-1, 2**54]], dtype=np.uint64))
    meta = {k:v for k,v in src.metadata.items() if k not in {"sha256","source_name"}}
    data = load_map(path,meta,key="signal")
    result = search(data, [[0.,0.,0.]], samples=1, threshold=float(2**54))
    assert result["active_pixels"] == 1
