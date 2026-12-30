"""Independent axial cover fixtures."""
import json
from types import SimpleNamespace
import numpy as np
import pytest
from benchmarks.access19b import cover


def test_closed_disk_strict_height_and_metal_exclusion():
    atoms = [SimpleNamespace(tipo_atomo=e, source_row=i) for i, e in
             enumerate(["Cu", "C", "N", "O", "C", "Fe", "CU"])]
    xyz = [[0, 0, 0], [.35, 0, 1], [0, np.nextafter(.35, 1), 8],
           [.1, .1, 2], [0, 0, 0], [0, 0, 7], [0, 0, 3]]
    assert json.loads(json.dumps(cover(atoms, xyz))) == [
        dict(source_row=0, count=2, highest_gap_nm=2),
        dict(source_row=6, count=0, highest_gap_nm=None)]


@pytest.mark.parametrize("xyz", [[], [[0, 0, np.nan]], [[1, 2]]])
def test_reject_invalid_pose(xyz):
    with pytest.raises(ValueError):
        cover([SimpleNamespace(tipo_atomo="CU")], xyz)
