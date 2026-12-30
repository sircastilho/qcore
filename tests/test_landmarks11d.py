"""Analytic three-pixel projection with a known missing end."""
import numpy as np
import pytest
from benchmarks.validation11 import make_map, SHAPE
from qcore_landmarks import search_partial


def trial(anchor=None, **kwargs):
    target = np.zeros(SHAPE, bool)
    target[20, 27:29] = True
    roi = np.ones_like(target)
    roi[:, :27] = False
    source = make_map(target.astype(float))
    if anchor is not None:
        kwargs.update(anchors=dict(indices=[1], xy_nm=source.xy([[20, anchor]])*.1,
                                   provenance="synthetic"), rms_nm=.01)
    return search_partial(source, [[0, -.08, 0], [0, 0, 0], [0, .08, 0]],
                          target=target, roi=roi, rotations=np.eye(3)[None],
                          **dict(dict(min_coverage=.5, tolerance=0), **kwargs))


def test_observed_union_and_guard():
    result = trial()
    assert result["best_iou"] == 1.
    assert [p["center_rc"] for p in result["poses"]] == [[20, 27]]
    assert result["poses"][0]["coverage"] == 2/3
    assert trial(min_coverage=.9)["best_iou"] == 2/3
    assert len(trial(full=True)["poses"]) == 2
    assert trial(full=True)["best_iou"] == 2/3


def test_gate_precedes_ranking_and_reports_incompatibility():
    assert trial(anchor=28)["best_iou"] == 2/3
    assert trial(anchor=26)["poses"] == []
    assert trial(anchor=26, min_coverage=.3)["best_iou"] == .5
    assert trial(anchor=5)["best_iou"] is None


@pytest.mark.parametrize("options", [dict(min_coverage=0), dict(min_coverage=2),
                                     dict(rms_nm=.1), dict(anchors={}),
                                     dict(anchors=dict(indices=[1,1], xy_nm=[[0,0]]*2,
                                                       provenance="test"), rms_nm=.1)])
def test_invalid_gate(options):
    with pytest.raises(ValueError):
        trial(**options)
