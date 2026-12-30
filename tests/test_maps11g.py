import numpy as np
import pytest
from benchmarks.maps11g import compute,compare_shifts
from benchmarks.oracle11g import run


def test_full_map_integer_reference():
    data,arrays=compute()
    ref=run()
    assert data["info"]["sha256"]==ref["sha256"]
    assert data["entries"]==ref["entries"]
    assert data["routes"]==ref["routes"]
    assert data["axis_nm"]==ref["axes_nm"]
    for y,row in enumerate(ref["entries"]):
        for x,label in enumerate(row):
            scores=[]
            for k,cu in enumerate(data["centers"]):
                for mode,prefix in (("allowed",""),("barred","barred_")):
                    expected=ref["routes"][mode][cu].get(label,dict(hops=-1,count=0))
                    for field in ("hops","count"):
                        assert arrays[prefix+field][y,x,k]==expected[field]
                scores.append(arrays["hops"][y,x,k])
            bits=sum(1<<k for k,v in enumerate(scores) if v==min(scores)) if label else 0
            assert arrays["winner_bits"][y,x]==bits


def test_axial_pairs_exclude_missing_and_keep_ties():
    entry=np.array([[-1,1],[1,2]])
    winners=np.array([[0,1],[1,3]])
    result=compare_shifts(entry,winners[...,None],winners,1)
    assert result==dict(pairs=4,missing_transition=2,paired=2,residue=2,hops=2,winners=2)
    with pytest.raises(ValueError):
        compare_shifts(entry,winners[...,None],winners,2)
