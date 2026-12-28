from pathlib import Path
import numpy as np
import pytest
from PIL import Image
from qcore_intake import inspect_pair
from benchmarks.stm_example import META

IMG = Path("results/task_08B/display.png")
PDB = Path("benchmarks/synthetic/task_02/adversarial.pdb")


@pytest.mark.parametrize("suffix",[".pdb",".cif"])
def test_preview(suffix):
    result = inspect_pair(IMG,PDB.with_suffix(suffix))
    assert not result["registered"] and not result["rates_computed"]
    assert result["structure"]["atoms"] == 12
    assert result["scan"]["shape"] == [2,3]
    assert result["scan"]["scope"] == "display only"


def test_second_model():
    assert inspect_pair(IMG,PDB,model=1)["structure"]["selected_model"] == 1


def test_xyz(tmp_path):
    p = tmp_path/"atom.xyz"
    p.write_text("1\ncomment\nC 1 2 3\n")
    assert inspect_pair(IMG,p)["structure"]["scope"]=="geometry only"
    p.write_text("1\ncomment\nC nan 2 3\n")
    with pytest.raises(ValueError):
        inspect_pair(IMG,p)


def test_stack(tmp_path):
    p = tmp_path/"stack.tif"
    a = Image.new("L",(2,2))
    a.save(p,save_all=True,append_images=[a])
    with pytest.raises(ValueError):
        inspect_pair(p,PDB)


@pytest.mark.parametrize("kind",["valid","masked","boolean"])
def test_numeric(tmp_path,kind):
    p = tmp_path/"field.npz"
    np.savez(p,v=np.ones((1,1),bool if kind=="boolean" else float),mask=[[kind!="masked"]])
    kw = dict(metadata=META,key="v",mask_key="mask")
    if kind=="valid":
        r = inspect_pair(p,PDB,profile=kw)
        assert "physical lateral calibration" in r["review_required"]
        assert "experimental acquisition" in r["review_required"]
    else:
        with pytest.raises(ValueError):
            inspect_pair(p,PDB,profile=kw)
