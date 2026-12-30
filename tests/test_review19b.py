"""Independent replay of the archived Task 19B candidate ledger."""
import csv
from collections import defaultdict
import json
from math import acos, degrees, fsum, hypot, isfinite
from pathlib import Path

import numpy as np
import pytest
from scipy.spatial.transform import Rotation


ROOT = Path(__file__).resolve().parents[1] / "results"
OUT = ROOT / "task_19B"


@pytest.fixture(scope="module")
def archive():
    prior = json.loads((ROOT / "task_19/sensitivity.json").read_text())["poses"]["held_out"]
    earlier = {name + str(n): row for name, angles in zip("ABC", (
        [17, -33, 62], [48, 29, -110], [129, 15, -8]))
        for n in (128, 512) for row in prior
        if row["xyz_degrees"] == angles and row["samples"] == n}
    assert len(earlier) == 6
    summary = json.loads((OUT / "results.json").read_text())
    ledger = defaultdict(list)
    with (OUT / "candidates.csv").open(newline="") as items:
        for row in csv.DictReader(items):
            ledger[row["group"]].append(row)
    assert set(ledger) == set(summary["groups"]) == {
        g + suffix for g in earlier for suffix in ("", "plus")}
    return earlier, summary, ledger


def test_coverage_and_pose_errors(archive):
    earlier, summary, ledger = archive
    for group, rows in ledger.items():
        base = earlier[group.removesuffix("plus")]
        info = summary["groups"][group]
        assert len(rows) == info["count"] == len({int(r["id"]) for r in rows})
        assert info["truth"] == base["true_entry"]["residue"]
        truth = Rotation.from_euler("xyz", base["xyz_degrees"], degrees=True).as_quat()
        poses = set()
        for row in rows:
            poses.add((int(row["rotation_index"]), float(row["x"]), float(row["y"])))
            q = np.array([float(row["r" + c]) for c in "xyzw"])
            assert abs(q @ q - 1) < 1e-12
            # arccos is ill-conditioned at unity. Compare cosines there.
            dot = abs(q @ truth)
            angle = float(row["deg"])
            assert 0 <= angle <= 180
            if dot > 1 - 1e-12:
                assert angle < 0.0002
            else:
                assert abs(angle - 2 * degrees(acos(dot))) < 1e-9
            distance = hypot(float(row["x"]) - .2, float(row["y"]) + .3)
            assert abs(float(row["shift"]) - distance) < 1e-12
        assert len(poses) == len(rows)
        if group.endswith("plus"):
            assert any(float(r["iou"]) == 1 and float(r["deg"]) < 1e-8
                       and float(r["shift"]) < 1e-12 and r["entry"] == info["truth"]
                       for r in rows)
        else:
            assert len(rows) == base["pairs"]
            assert sum(r["entry"] == info["truth"] for r in rows) == base["matching_pairs"]
            assert max(float(r["iou"]) for r in rows) == pytest.approx(base["best_iou"], abs=1e-12)
            assert min(float(r["deg"]) for r in rows) == pytest.approx(base["retained_min_deg"], abs=1e-9)


def test_independent_ranking(archive):
    _, summary, ledger = archive
    assert sorted(map(tuple, summary["models"].values())) == sorted([
        (0, 0, 0, 0), (1.5, 0, 0, 0), (0, 0, 3, 0), (0, 0, -3, 0),
        (1.5, 0, 3, 0), (1.5, 0, -3, 0), (0, 1.5, 3, 0), (1.5, 0, 0, 3),
        (.5, 0, 1, 0), (4.5, 0, 9, 0)])
    for group, rows in ledger.items():
        info = summary["groups"][group]
        assert set(info["winners"]) == set(summary["models"])
        for model, weights in summary["models"].items():
            def key(row):
                terms = [float(row[k]) * w for k, w in
                         zip(("h", "patch", "q", "alt"), weights, strict=True)]
                total = fsum([float(row["iou"]), *terms])
                assert isfinite(total)
                return -total, int(row["id"])

            ranked = sorted(rows, key=key)
            winner = info["winners"][model]
            assert int(ranked[0]["id"]) == winner["id"]
            assert ranked[0]["entry"] == winner["entry"]
            assert abs(float(ranked[0]["deg"]) - winner["deg"]) < 1e-9
            first = next((i for i, r in enumerate(ranked, 1) if r["entry"] == info["truth"]), None)
            assert first == winner["first_match"]
