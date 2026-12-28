import pytest
from qcore_preview import roi_mask, preview
from qcore_intake import inspect_pair

IMG="results/task_08B/display.png"
PDB="benchmarks/synthetic/task_02/adversarial.pdb"


@pytest.mark.parametrize("bounds",[[0,0,0,2],[False,1,0,2],[0,2,0,4],[-1,1,0,2],[1.,2,0,2]])
def test_invalid(bounds):
    pair=inspect_pair(IMG,PDB)
    with pytest.raises(ValueError):
        roi_mask(dict(pair=pair,rc_stop_exclusive=bounds),pair)


def test_replay():
    pair=inspect_pair(IMG,PDB)
    r=dict(pair=pair,rc_stop_exclusive=[0,2,1,3])
    assert roi_mask(r,pair).tolist()==[[False,True,True]]*2
    with pytest.raises(ValueError):
        roi_mask(r,inspect_pair(IMG,PDB,model=1))


def test_escape(tmp_path):
    p=tmp_path/"<script>.xyz"
    p.write_text("1\n\nC 0 0 0\n")
    assert "<script>.xyz" not in preview(IMG,p)
