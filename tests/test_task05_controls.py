"""Analytic checks specified independently of the finite orientation comparison."""
import numpy as np
import pytest
from benchmarks.task_04_pose import project, Pose
from benchmarks.task_05_validate import experiment, image, SITES


def test_sign_pair():
    for sign in (-1,1):
        p=Pose((30*sign,0,0))
        x,y,_=SITES.T
        expected=np.column_stack([x,np.sqrt(3)*y/2,sign*y/2])
        np.testing.assert_allclose(p.forward(SITES),expected,atol=1e-14,rtol=0)
        np.testing.assert_allclose(p.forward([0,0,2]),[0,-sign,np.sqrt(3)],atol=1e-14,rtol=0)


@pytest.mark.parametrize("degree",[90,180,270])
def test_unlabelled_square(degree):
    xyz=np.array([[1,1,0],[1,-1,0],[-1,1,0],[-1,-1,0]])
    moved=Pose((0,0,degree)).forward(xyz)
    assert not np.array_equal(moved,xyz)
    np.testing.assert_array_equal(image(project(moved),.125),image(project(xyz),.125))


def test_hidden_marker_and_heights():
    data=experiment()
    a,b=data["hidden_xy_A"]
    assert np.linalg.norm(np.subtract(a,b))==pytest.approx(2)
    assert set(data["masks"][0]["perfect_matches"])=={(30,0,45),(-30,0,45)}
    h=data["signed_height_rms_A"]
    assert [p for p,d in zip(data["angles"],h) if d<1e-10]==[p for p in data["angles"] if p[0]==30]
    assert h[data["angles"].index((-30,0,45))]==pytest.approx(np.sqrt(np.mean(SITES[:,1]**2)))
    exact=next(x for x in data["sensitivity"] if x["noise_A"]==0 and x["scale"]==1)
    assert exact["truth_in_best_of_100"]==exact["nonunique_of_100"]==100
