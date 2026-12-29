import numpy as np
from qcore_orientation import search
from benchmarks.validation11 import XYZ, ROT, raster, make_map


def test_clipping_warning_does_not_change_objective():
    signal=raster(XYZ,ROT[1]).astype(float)
    roi=np.ones_like(signal,bool)
    roi[:,:24]=False
    full=search(make_map(signal), XYZ, threshold=.5, rotations=ROT[1:2])
    partial=search(make_map(signal), XYZ, threshold=.5, roi=roi, rotations=ROT[1:2])
    assert not full["visibility"]["possible_truncation"]
    assert partial["visibility"]["foreground_at_roi"]==int(signal[:,24].sum())
    assert partial["visibility"]["positive_outside_region"]==101
    assert partial["visibility"]["possible_truncation"]
    assert partial["best_iou"]<=188/289


def test_missing_and_border_evidence():
    image=np.zeros((46,53))
    image[0,0]=image[8,20]=1
    image[8,19]=np.nan
    result=search(make_map(image),[[0,0,0]],threshold=.5,samples=1)
    assert result["visibility"]["foreground_at_scan_edge"]==1
    assert result["visibility"]["foreground_at_invalid"]==1
    assert result["visibility"]["foreground_at_roi"]==0
    assert result["spread"]["rotation_indices"]==1
    assert result["spread"]["max_center_shift_nm"]>0
