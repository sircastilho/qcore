import hashlib
import json
from pathlib import Path

import pytest
from qcore_workflow import main, selection, coordinates


def test_partial_to_fixed_endpoints(tmp_path):
    pdb = "benchmarks/structures/6IQZ/6IQZ.pdb"
    folder = Path("benchmarks/synthetic/task_11")
    image = folder / "footprint.csv"
    atoms, info = selection(pdb, scope="protein-metals")
    xyz = coordinates(atoms)
    ids = [0, 100, 200]
    anchors = dict(structure_sha256=info["sha256"],
                   map_sha256=hashlib.sha256(image.read_bytes()).hexdigest(),
                   source_rows=[info["rows"][i] for i in ids],
                   xy_nm=(xyz-xyz.mean(0))[ids, :2].tolist(), rms_nm=.01,
                   provenance="Synthetic identity fixture only")
    config, poses, out = [tmp_path / s for s in ("config", "poses", "out")]
    args = ["orient", pdb, str(poses), "--image", str(image), "--profile",
            str(folder/"profile.json"), "--threshold", ".5", "--scope", "protein-metals",
            "--samples", "1", "--tolerance", "0", "--partial", str(config)]
    config.write_text(json.dumps(dict(min_coverage=.5, landmarks=anchors)))
    main(args)
    main(["channels", pdb, str(out), "--scope", "protein-metals", "--alignment", str(poses),
          "--disk", "0", "0", ".35", "--target-row", "9342", "--continuity", "-k", "2"])
    paths = json.loads(out.read_text())["continuity_by_start_row"]["7135"]
    assert sorted(p["total_A"] for p in paths) == pytest.approx([37.602730, 40.080848])
    anchors["map_sha256"] = "0"*64
    config.write_text(json.dumps(dict(min_coverage=.5, landmarks=anchors)))
    poses.unlink()
    with pytest.raises(SystemExit):
        main(args)
    assert not poses.exists()
