"""Independent import and preview regression checks for TASK 08C2."""
from base64 import b64decode
from io import BytesIO
import re

import numpy as np
from PIL import Image
import pytest

from qcore_maps import load_map
from qcore_preview import preview

META = dict(acquisition_id="synthetic", frame_id="test", observable="contrast",
            unit="a.u.", stage="synthetic", history=[], spatial_unit="px",
            origin_xy=[0,0], column_step_xy=[1,0], row_step_xy=[0,-1])


@pytest.fixture
def archive(tmp_path):
    p = tmp_path/"channels.npz"
    np.savez(p,x=[[1,2],[3,4]],y=[[5,6],[7,8]],v=[[True,False],[True,True]])
    return p


@pytest.mark.parametrize("extra",[dict(mask="v"),dict(shape=[1,1]),dict(channel="y")])
def test_no_silent_metadata_replacement(archive,extra):
    with pytest.raises(ValueError):
        load_map(archive,META|extra,key="x")


@pytest.mark.parametrize("key,acq",[("x","different"),("y","synthetic")])
def test_pixel_channel_identity(archive,key,acq):
    a = load_map(archive,META,key="x")
    b = load_map(archive,dict(META,acquisition_id=acq),key=key)
    with pytest.raises(ValueError):
        a.locate_in(b,[0,0])


def test_uint16_contrast(tmp_path):
    path = tmp_path/"scan.tif"
    signal = np.array([[1000,2000],[3000,4000]],dtype=np.uint16)
    Image.fromarray(signal).save(path)
    html = preview(path,"benchmarks/synthetic/task_02/adversarial.pdb")
    raw = b64decode(re.search(r'"png":\s*"([^"]+)"',html)[1])
    with Image.open(BytesIO(raw)) as display:
        assert len(np.unique(np.asarray(display.convert("L")))) == 4
    with Image.open(path) as source:
        np.testing.assert_array_equal(np.asarray(source),signal)
