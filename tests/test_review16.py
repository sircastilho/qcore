"""Exercise the paired review without mapping a desktop window."""
import numpy as np
import pytest
from matplotlib.figure import Figure
from qcore_review import analyze, demo, draw, options


def test_required_output():
    with pytest.raises(ValueError):
        options(dict(demo(),output=""))


def test_projection_and_entry(tmp_path):
    bundle = analyze(options(dict(demo(),output=str(tmp_path/"demo"),samples="1")))
    fig = Figure()
    text = draw(fig,bundle,0)
    assert "A:LYS408" in text and "4 hops" in text and "2 minimum-hop" in text
    ax = fig.axes[0]
    result, source, graph, poses, xyz = bundle
    projected = xyz[:,:2]-xyz[:,:2].mean(axis=0)
    projected += poses["poses"][0]["center_xy_nm"]
    for marker,row in zip(ax.collections[-2:],(9342,7135)):
        expect = projected[result["structure"]["rows"].index(row)]
        np.testing.assert_allclose(marker.get_offsets()[0],expect,rtol=0,atol=1e-12)
    np.testing.assert_allclose(ax.collections[0].get_coordinates()[0,0],[-5.05,5.05])
