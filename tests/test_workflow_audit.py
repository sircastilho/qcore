"""Check a complete local launch, alignment replay and ambiguous endpoints."""
import json
from pathlib import Path
import subprocess
import sys
import pytest
from qcore_workflow import main

ROOT = Path(__file__).resolve().parents[1]


def test_demo_from_another_directory(tmp_path):
    command = [sys.executable, str(ROOT/"qcore_workflow.py"), "demo", "local"]
    subprocess.run(command, cwd=tmp_path, check=True)
    out = tmp_path/"local"
    graph = json.loads((out/"graph.json").read_text())
    assert len(graph["trace"]["poses"]) == 54
    assert "VAL432" in (out/"summary.txt").read_text()
    with pytest.raises(SystemExit):
        main(["demo",str(out)])


def test_coincident_start_keeps_other_poses(tmp_path):
    args = ["channels","benchmarks/structures/6IQZ/6IQZ.pdb",str(tmp_path/"graph.json"),
            "--scope","protein-metals","--alignment",str(tmp_path/"poses.json"),
            "--disk","0","0","0.35","--target-row","7135"]
    d = "benchmarks/synthetic/task_11/"
    main(["orient",args[1],args[6],"--scope","protein-metals","--image",d+"footprint.csv",
          "--profile",d+"profile.json","--threshold",".5","--tolerance",".1"])
    main(args)
    trace = json.loads(Path(args[2]).read_text())["trace"]
    assert len(trace["poses"]) == 54
    assert sum(p["status"]=="already_at_target" for p in trace["poses"]) == 19
    assert len(trace["routes_by_source"]) == 11
