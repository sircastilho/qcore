"""Independent, source-bound replay checks for the paired preview."""
from itertools import combinations
import json
from pathlib import Path

import numpy as np
from PIL import Image
import pytest

from qcore_intake import inspect_pair
from qcore_maps import load_map
from qcore_preview import roi_mask

RAMP = Path("results/task_08B/display.png")
PDB = Path("benchmarks/synthetic/task_02/adversarial.pdb")


def saved(pair, bounds):
    return json.loads(json.dumps(dict(pair=pair, rc_stop_exclusive=bounds, view_y_deg=-87)))


@pytest.mark.parametrize("rows", list(combinations(range(3), 2)))
@pytest.mark.parametrize("cols", list(combinations(range(4), 2)))
def test_all_ramp_rectangles(rows, cols):
    pair = inspect_pair(RAMP, PDB)
    mask = roi_mask(saved(pair, rows + cols), pair)
    with Image.open(RAMP) as image:
        selected = np.asarray(image)[mask]
    expected = [40*(3*r+c) for r in range(*rows) for c in range(*cols)]
    assert selected.tolist() == expected


@pytest.mark.parametrize("changed", ["image", "structure"])
def test_same_name_and_shape_different_source(tmp_path, changed):
    image, structure = tmp_path/RAMP.name, tmp_path/PDB.name
    image.write_bytes(RAMP.read_bytes())
    structure.write_bytes(PDB.read_bytes())
    record = saved(inspect_pair(image, structure), [0, 1, 0, 1])
    if changed == "image":
        Image.new("L", (3, 2), 0).save(image)
    else:
        structure.write_bytes(PDB.read_bytes()+b"\n")
    with pytest.raises(ValueError):
        roi_mask(record, inspect_pair(image, structure))


@pytest.mark.parametrize("change", [
    dict(mask_key="alternate"), dict(key="other"),
    dict(metadata=dict(origin_xy=[1,0])), dict(metadata=dict(column_step_xy=[-1,0])),
    dict(metadata=dict(unit="S")), dict(metadata=dict(acquisition_id="other")),
])
def test_same_numeric_file_different_interpretation(tmp_path, change):
    path = tmp_path/"test.npz"
    values = np.array([[1.,2.,3.],[4.,5.,np.nan]])
    mask = np.array([[True,False,True],[True,True,True]])
    np.savez(path, signal=values, other=values, mask=mask, alternate=mask[:,::-1])
    meta = dict(acquisition_id="control", observable="linear_conductance", unit="nS",
                stage="synthetic", history=[], spatial_unit="nm", origin_xy=[0,0],
                column_step_xy=[1,0], row_step_xy=[0,-1])
    profile = dict(key="signal", mask_key="mask", metadata=meta)
    pair = inspect_pair(path, PDB, profile=profile)
    record = saved(pair, [0,2,1,3])
    data = load_map(path, **profile)
    assert data.values[roi_mask(record,pair) & data.valid].tolist() == [3.,5.]
    altered = profile | change
    altered["metadata"] = meta | change.get("metadata", {})
    with pytest.raises(ValueError):
        roi_mask(record, inspect_pair(path, PDB, profile=altered))
