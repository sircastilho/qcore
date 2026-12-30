import numpy as np
from benchmarks.probe11h import envelope
from benchmarks.visible11h import raster


def test_substrate_and_tied_residues():
    xyz=np.array([[0.,0.,1.],[.1,0.,1.],[.1,.1,.6]])
    h,ids,ties=envelope(xyz,np.full(3,.15),np.arange(3),
                        np.array([[[0.,0.],[1.,1.]]]),"flat",.35,30)
    np.testing.assert_allclose(h,[[1.15,0]])
    assert ties=={0:[0,1]} and ids[0,1]==-1


def test_occluded_sites_do_not_add_projected_area():
    xyz=np.array([[0.,0.,1.],[0.,0.,.5]])
    z,owner=raster(xyz,np.full(2,.125),np.arange(2),pitch=.01,half=20)
    assert np.all(owner[np.isfinite(z)]==0)
    assert np.all(owner[~np.isfinite(z)]==-1)
