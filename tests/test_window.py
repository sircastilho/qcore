import json
import numpy as np
import pytest
from qcore_window import load_window

META = dict(acquisition_id="test", observable="current", unit="nA", stage="synthetic", history=[])
PROFILE = dict(shape_rc=[2,3], size_nm=[12,6], first_center_nm=[1,2],
               col_direction=[0,1], row_direction=[-1,0], convention="outer_edges")


def scan(tmp_path, profile):
    p = tmp_path/"scan.csv"
    p.write_text("1,2,3\n4,5,6\n")
    return load_window(p, META, profile)


@pytest.mark.parametrize("mode,end", [("outer_edges",[-2,10]),("first_to_last",[-5,14])])
def test_window(tmp_path, mode, end):
    m = scan(tmp_path,dict(PROFILE, convention=mode))
    np.testing.assert_allclose(m.xy([1,2]),end)
    assert m.values[1,2] == 6


@pytest.mark.parametrize("change",[dict(shape_rc=[3,2]),dict(shape_rc=[2.,3.]),
    dict(size_nm=[0,2]),dict(convention=None),dict(col_direction=[1,0])])
def test_invalid(tmp_path,change):
    with pytest.raises(ValueError):
        scan(tmp_path, PROFILE | change)


def test_paper_cannot_calibrate(tmp_path):
    with open("examples/colombo_s9a.json") as f, pytest.raises(ValueError):
        scan(tmp_path,json.load(f))
