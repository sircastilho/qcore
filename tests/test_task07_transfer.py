"""Check unit conversion, frame compatibility and invalid-sample handling."""
import json
import pytest
import numpy as np
from benchmarks.task_07_validate import DATA
from qcore_maps import load_map


def read(**changes):
    m=json.loads((DATA/"calibration.json").read_text())
    return load_map(DATA/"signal.csv",dict(m,**changes))


def test_unit_and_direction():
    a=read()
    b=read(spatial_unit="angstrom", origin_xy=[180,-80],column_step_xy=[-20,-10],row_step_xy=[-10,30])
    np.testing.assert_allclose(a.locate_in(b,[[2,3],[0,0],[1,1.75]]),[[0,0],[2,3],[1,1.25]],atol=1e-12,rtol=0)
    assert b.area_per_pixel==pytest.approx(a.area_per_pixel*100)
    assert a.rc(a.xy([10,20]))[0]==pytest.approx(10)


@pytest.mark.parametrize("changes",[dict(frame_id="other"),dict(spatial_unit="px")])
def test_refuse_unregistered(changes):
    with pytest.raises(ValueError):
        read().locate_in(read(**changes),[0,0])


def test_keep_nonfinite(tmp_path):
    path=tmp_path/"invalid.csv"
    path.write_text("nan,1\n-1,inf\n")
    m=json.loads((DATA/"calibration.json").read_text())
    a=load_map(path,m)
    assert np.isnan(a.values[0,0]) and np.isinf(a.values[1,1])
    assert a.summary()==dict(count=2,excluded=2,mean=0.,unit="pA")
    assert not a.values.flags.writeable
    assert not a.valid.flags.writeable


def test_reject_numerically_singular():
    with pytest.raises(ValueError):
        read(row_step_xy=[2,1+1e-13])
