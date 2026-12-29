"""CLI replay against the deposited structure and a synthetic footprint."""
import json
from pathlib import Path
import pytest
from qcore_workflow import main, selection, preference_inputs
from qcore_intake import inspect_pair

PDB="benchmarks/structures/6IQZ/6IQZ.pdb"
BASE="benchmarks/synthetic/task_11/"
IMG=BASE+"footprint.csv"
PROFILE=BASE+"profile.json"


def test_pose_to_graph(tmp_path):
    pair=inspect_pair(IMG,PDB,profile=json.loads(Path(PROFILE).read_text()))
    roi=tmp_path/"roi.json"
    roi.write_text(json.dumps(dict(pair=pair,rc_stop_exclusive=[2,99,2,99])))
    out=tmp_path/"poses.json"
    main(["orient",PDB,str(out),"--image",IMG,"--profile",PROFILE,"--roi",str(roi),
          "--samples","1","--threshold","0.5","--scope","protein-metals","--tolerance","0",
          "--surface",BASE+"surface.json"])
    alignment=json.loads(out.read_text())
    assert alignment["best_iou"]==1 and alignment["surface_order"]==[0]
    trace=tmp_path/"trace.json"
    args=["channels",PDB,str(trace),"--scope","protein-metals","--alignment",str(out),
          "--disk","0","0",".35","--target-row","9342","-k","1"]
    main(args)
    record=json.loads(trace.read_text())
    summary=next(iter(record["trace"]["routes_by_source"].values()))["minimum"]
    assert summary["hops"]==4 and summary["count"]==2
    assert {record["graph"]["nodes"][i]["label"] for i in summary["obligatory"]}=={"A:VAL432","A:HIS398"}
    alignment["poses"][0]["center_xy_nm"][0]+=1
    out.write_text(json.dumps(alignment))
    with pytest.raises(SystemExit):
        main(args[:2]+[str(tmp_path/"changed.json")]+args[3:])
    assert not (tmp_path/"changed.json").exists()


def test_identity_and_calibration(tmp_path):
    a,info=selection(PDB,scope="protein-metals")
    assert len(a)==4257
    atom=a[0]
    atom.tipo_atomo="?"
    with pytest.raises(ValueError):
        preference_inputs([atom])
    with pytest.raises(ValueError):
        selection("unlabelled.xyz")
    with pytest.raises(SystemExit):
        main(["channels",PDB,str(tmp_path/"x"),"--target-row","9342"])
