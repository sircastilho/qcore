"""Compare sampled poses with an independent point-pair histogram oracle."""
import numpy as np
from benchmarks.validation11 import XYZ, ROT, RC, SHAPE, oracle, make_map, run
from qcore_orientation import search


def test_all_retained_hypotheses():
    cases = run()
    for name in ('clean','noisy','low_threshold','high_threshold','broadened'):
        assert cases[name]['winner']==1
        np.testing.assert_array_equal(cases[name]['center'],RC)
    assert cases['ambiguous']['retained']==2
    assert cases['radius_ignored']['winner']==2
    assert cases['radius_ignored']['retained']==7


def test_full_area_at_map_edges():
    target = np.zeros(SHAPE,bool)
    target[:4,:5]=True
    ref = oracle(XYZ,target)
    out = search(make_map(target),XYZ,target=target,rotations=ROT,tolerance=0)
    assert out['best_iou'] < .1
    assert {(p['rotation_index'],*p['center_rc']) for p in out['poses']}==set(ref)
    assert min(r for _,r,_ in ref)<0


def test_refine_against_explicit_rotation_replay():
    from benchmarks.validation11 import XYZ, ROT, raster, make_map
    from qcore_orientation import search
    source = make_map(raster(XYZ, ROT[1]))
    original = search(source, XYZ, threshold=.5, samples=16, seed=12)
    refined = search(source, XYZ, threshold=.5, samples=16, seed=12, refine=True)
    assert len(refined["rotations"]) > 16
    assert refined["best_iou"] >= original["best_iou"]
    replay = search(source, XYZ, threshold=.5, rotations=refined["rotations"])
    assert replay["poses"] == refined["poses"]
