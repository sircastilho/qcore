import numpy as np
from benchmarks.compare11j import solid_clearance, fractions


def test_vertical_vs_solid_on_same_samples():
    x=np.array([0.,.25,.34])
    z=np.array([-.01,-.02,-.03])
    labels=np.array([0,1,1])
    vertical,log0=fractions(labels,-z,10.)
    for lift in (0.,.1):
        gaps=solid_clearance(x,z-lift,0.,"flat")
        p,s=fractions(labels,gaps,10.)
        np.testing.assert_allclose(p,vertical,atol=1e-14,rtol=0)
        np.testing.assert_allclose(s,log0-10*lift,atol=1e-14,rtol=0)
    a,b=[fractions(labels,solid_clearance(x,z-l,0.,"sphere"),10.) for l in (0.,.1)]
    assert b[1]<a[1] and not np.allclose(a[0],b[0])
