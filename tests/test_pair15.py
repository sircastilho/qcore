"""Independent checks for paired intake using the public 6IQZ synthetic control."""
from hashlib import sha256
import json
from pathlib import Path

import pytest

from qcore_pair import run


ROOT = Path(__file__).resolve().parents[1] / "benchmarks"
PDB = ROOT / "structures/6IQZ/6IQZ.pdb"
DATA = ROOT / "synthetic/task_11"
IMAGE = DATA / "footprint.csv"
PROFILE = DATA / "profile.json"


def exercise(out, **options):
    settings = dict(threshold=.5, disk=(0., 0., .35), target_row=9342,
                    samples=1, tolerance=0., surface=DATA/"surface.json")
    run(PDB, IMAGE, PROFILE, out, **(settings | options))


def test_pair_replays_known_synthetic_pose(tmp_path):
    out = tmp_path/"session"
    exercise(out)
    poses = out/"poses.json"
    alignment = json.loads(poses.read_text())
    record = json.loads((out/"graph.json").read_text())
    summary = json.loads((out/"summary.json").read_text())
    assert summary["target_row"] == 9342
    assert summary["map_sha256"] == sha256(IMAGE.read_bytes()).hexdigest()
    assert summary["counts"]["connected"] == sum(summary["counts"].values()) == 1
    assert summary["poses"][0]["status"] == "connected"
    assert alignment["best_iou"] == 1.
    assert alignment["structure"]["sha256"] == sha256(PDB.read_bytes()).hexdigest()
    assert record["alignment_sha256"] == sha256(poses.read_bytes()).hexdigest()
    trace = record["trace"]
    assert len(alignment["poses"]) == len(trace["poses"]) == 1
    assert trace["poses"][0]["status"] == "connected"
    minimum = next(iter(trace["routes_by_source"].values()))["minimum"]
    assert (minimum["hops"], minimum["count"]) == (4, 2)
    labels = {node["id"]:node["label"] for node in record["graph"]["nodes"]}
    assert {labels[i] for i in minimum["obligatory"]} == {"A:VAL432", "A:HIS398"}


def test_existing_output_is_preserved(tmp_path):
    marker = tmp_path/"summary.json"
    marker.write_text("previous")
    with pytest.raises(FileExistsError):
        exercise(tmp_path)
    assert marker.read_text() == "previous"
    assert list(tmp_path.iterdir()) == [marker]


@pytest.mark.parametrize("invalid", [dict(target_row=999999),dict(disk=(0.,0.,-.1))])
def test_bad_route_input_leaves_no_partial_result(tmp_path, invalid):
    out = tmp_path/"failed"
    with pytest.raises(ValueError):
        exercise(out, **invalid)
    assert not out.exists()
