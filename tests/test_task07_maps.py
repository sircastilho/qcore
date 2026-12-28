"""Independent affine and provenance checks on synthetic arrays only."""
from hashlib import sha256

import numpy as np
import pytest

from qcore_maps import load_map


@pytest.fixture
def metadata():
    return dict(acquisition_id="synthetic-07", observable="current", unit="pA",
                stage="synthetic", history=[], origin_xy=[10, -5],
                column_step_xy=[2, 1], row_step_xy=[1, -3], spatial_unit="nm")


@pytest.fixture
def source(tmp_path):
    path = tmp_path / "signal.csv"
    path.write_text("1,2,3,4\n5,6,7,8\n9,10,11,12\n")
    return path


def test_centers_skew_and_reversed_axis(source, metadata):
    raw = source.read_bytes()
    digest = sha256(raw).hexdigest()
    data = load_map(source, dict(metadata, sha256=digest))
    assert data.sha256 == digest
    assert data.area_per_pixel == pytest.approx(7)
    np.testing.assert_array_equal(data.values, np.arange(1, 13).reshape(3, 4))
    rc = [[0, 0], [2, 0], [0, 3], [2, 3], [.5, 1.25]]
    xy = [[10, -5], [12, -11], [16, -2], [18, -8], [13, -5.25]]
    np.testing.assert_allclose(data.xy(rc), xy, atol=1e-12, rtol=0)
    np.testing.assert_allclose(data.rc(xy), rc, atol=1e-12, rtol=0)
    assert source.read_bytes() == raw


def test_analytic_inverse(source, metadata):
    data = load_map(source, metadata)
    points = np.random.default_rng(7107).random((12, 9, 2)) * [2, 3]
    row, col = points[..., 0], points[..., 1]
    world = np.stack((10+2*col+row, -5+col-3*row), axis=-1)
    np.testing.assert_allclose(data.rc(world), points, atol=1e-12, rtol=0)
    np.testing.assert_allclose(data.xy(points), world, atol=1e-12, rtol=0)


@pytest.mark.parametrize("empty", [False, True])
def test_mask_selection(tmp_path, metadata, empty):
    path = tmp_path / "channels.npz"
    values = np.array([[-5., 300., 0.], [300., 8., 300.]])
    mask = (values != 300) & (not empty)
    np.savez(path, signal=values, valid=mask, alternative=-values)
    raw = path.read_bytes()
    data = load_map(path, metadata, key="signal", mask_key="valid")
    np.testing.assert_array_equal(data.values, values)
    np.testing.assert_array_equal(data.valid, mask)
    assert data.summary()["count"] == (0 if empty else 3)
    assert data.summary()["mean"] == (None if empty else 1)
    assert path.read_bytes() == raw


@pytest.mark.parametrize("changes", [
    {"sha256": "0"*64}, {"stage":"unknown"}, {"stage":"processed"},
    {"stage":"interpolated"}, {"observable":""}, {"unit":""},
    {"acquisition_id":""}, {"origin_xy":[0, np.inf]}, {"row_step_xy":[4,2]},
    {"column_step_xy":[0,0]}, {"column_step_xy":[1]}, {"spatial_unit":"unknown"},
])
def test_invalid_metadata(source, metadata, changes):
    with pytest.raises(ValueError):
        load_map(source, {**metadata, **changes})


@pytest.mark.parametrize("mask", [np.ones((3,2), bool), np.ones((2,3), int)])
def test_reject_invalid_mask(tmp_path, metadata, mask):
    path = tmp_path / "invalid.npz"
    np.savez(path, signal=np.ones((2,3)), mask=mask)
    with pytest.raises(ValueError):
        load_map(path, metadata, key="signal", mask_key="mask")
