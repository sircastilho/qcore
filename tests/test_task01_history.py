"""Regress source-executed historical grid cardinalities and labels."""

import json
from itertools import product
from pathlib import Path

import pytest


@pytest.mark.parametrize(("configuration", "ny"), [("5x5x1", 5), ("5x6x1", 6)])
def test_historical_grid_cardinality_and_labels(configuration, ny):
    report = Path(__file__).resolve().parents[1] / "results" / "task_01_history.json"
    audit = json.loads(report.read_text(encoding="utf-8"))
    assert audit["revision_count"] == len(audit["revisions"]) == 15
    assert set(audit["blobs"]) == {
        source for revision in audit["revisions"] for source in revision["sources"].values()
    }
    expected = tuple(product(range(5), range(ny), range(1)))
    assert audit["blobs"]
    for blob in audit["blobs"].values():
        actual = blob["configurations"][configuration]
        assert actual["cell_count"] == 5 * ny
        assert tuple(map(tuple, actual["indices"])) == expected
        labels = [f"grid_{i}_{j}_{k}" for i, j, k in expected]
        assert actual["labels"] == labels
        assert all(
            label in labels
            for membership in ("exclusive_atom_membership", "expanded_atom_membership")
            for assigned_labels in actual[membership].values()
            for label in assigned_labels
        )
