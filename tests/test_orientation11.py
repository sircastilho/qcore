"""Controlled limits for directed calibration and sampled rigid poses."""
import json
import numpy as np
import pytest
from qcore_maps import load_map
from qcore_orientation import search, transform
from qcore_surface import Surface


@pytest.fixture
def source(tmp_path):
    p = tmp_path/'toy.csv'
    p.write_text("0,1,1,1\n0,0,0,nan\n0,0,0,0\n")
    return load_map(p,dict(origin_xy=[2,4], column_step_xy=[0,5], row_step_xy=[-10,0],
                            spatial_unit="angstrom",history=[],stage="synthetic",
                            acquisition_id="toy",observable="height",unit="nm"))


def test_line_and_directed_axes(source):
    xyz = [[0,0,0],[0,1,0]]
    result = search(source,xyz,threshold=1,samples=1,tolerance=0)
    p, = result['poses']
    assert p['center_rc']==[0,2] and p['iou']==1
    np.testing.assert_allclose(transform(xyz,result['pivot_nm'],p),[[.2,.9,0],[.2,1.9,0]])
    assert json.loads(json.dumps(result))==result


def test_broadening_and_mask(source):
    r = search(source,[[0,0,0]],threshold=.5,broadening_nm=.5,samples=1)
    assert r['best_iou']==1
    roi = np.zeros_like(source.valid)
    roi[0,3] = roi[1,3] = True
    r = search(source,[[0,0,0]],target=roi,roi=roi,broadening_nm=.5,samples=1)
    assert r['best_iou']==1/3
    assert [p['center_rc'] for p in r['poses']]==[[0,2],[0,3],[0,4]]


def test_reproducible_score(source):
    kw = dict(samples=5,seed=8,threshold=.9,areas=[1],hydrophobic=[0],
              charges=[1],surface=Surface(charge=-1))
    result = search(source,[[2,0,9]],**kw)
    assert result==search(source,[[2,0,9]],**kw)
    assert len(result['poses'])==15
    assert result['poses'][0]['surface']['total']==pytest.approx(4/3)
    assert result['rotations'][0]==np.eye(3).tolist()


@pytest.mark.parametrize("invalid",[
    dict(threshold=None),dict(threshold=3),dict(tolerance=-1),dict(tolerance=1.1),
    dict(rotations=[-np.eye(3)]),dict(rotations=[np.eye(3)*1.2]),dict(samples=False),
    dict(broadening_nm=-1),dict(roi=np.ones((3,4))),dict(target=np.ones((3,4),bool))])
def test_reject(source,invalid):
    with pytest.raises(ValueError):
        search(source,[[0,0,0]],**(dict(threshold=.5)|invalid))


@pytest.mark.parametrize("item,value",[
    ("xyz",[]),("xyz",[[0,1,np.nan]]),("xyz",[0,1,1]),("pivot",None),
    ("pivot",[0,1,np.inf]),("center_xy_nm",[0]),("center_xy_nm",[0,np.nan]),
    ("rotation",-np.eye(3)),("rotation",np.eye(2)),("rotation",np.eye(3)*1.01),
    ("rotation",np.full((3,3),np.nan))])
def test_malformed_replay(item,value):
    data = dict(xyz=[[0,0,0]],pivot=[0,0,0],center_xy_nm=[0,0],rotation=np.eye(3))
    data[item] = value
    with pytest.raises(ValueError):
        transform(data.pop("xyz"),data.pop("pivot"),data)


def test_raster_memory_and_empty_support(source):
    with pytest.raises(ValueError,match="budget"):
        search(source,[[0,0,0]],threshold=1,samples=1,broadening_nm=1e6)
