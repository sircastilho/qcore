import numpy as np
import pytest
from benchmarks.targets12g import project, verified


def test_ties_and_disconnected_entries():
    mass,missing,mean=project([[.2],[.3],[.5]],[[1,1,3,None],[None]*4,[4,None,2,None]])
    assert mass[0,[3,0,4]].tolist()==[.2,.3,.5]
    np.testing.assert_allclose(missing,[[.3,.8,.3,1]])
    np.testing.assert_allclose(mean,[[2.2/.7,1,1.6/.7,np.nan]])


def test_random_reference_and_variation_contraction():
    rng=np.random.default_rng(1207)
    for _ in range(100):
        p=rng.dirichlet(np.ones(25),4).T
        h=rng.integers(1,9,size=(25,4))
        mass,_,mean=project(p,h)
        ref=np.zeros((4,16))
        for row,w in zip(h,p):
            ref[:,sum(2**i for i,v in enumerate(row) if v==min(row))]+=w
        np.testing.assert_allclose(mass,ref)
        np.testing.assert_allclose(mean,p.T@h)
        assert np.all(abs(np.diff(mass,axis=0)).sum(1)<=abs(np.diff(p,axis=1)).sum(0)+1e-14)


def test_provenance_rejected(tmp_path):
    p=tmp_path/"example.json"
    p.write_text("{}")
    with pytest.raises(ValueError,match="mismatch"):
        verified(p,{str(p):"0"*64})


@pytest.mark.parametrize("shares",[[[.9]],[[1.1],[-.1]],[[np.nan]]])
def test_invalid_distribution(shares):
    with pytest.raises(ValueError):
        project(shares,[[1,2,3,4]]*len(shares))
