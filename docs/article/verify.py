"""Recalculate article tables and audit preserved synthetic comparison records."""
from pathlib import Path
import json
from tempfile import TemporaryDirectory
import numpy as np
from benchmarks.attenuation13 import compare
from benchmarks.oracle13e import factors
from benchmarks.oracle13h import allowed
from benchmarks.stability14 import run as structural
from qcore_pair import run as paired

DATA = Path(__file__).parent/"evidence"


def verify():
    if not __debug__:
        raise RuntimeError("Verification requires assertions")
    structural()
    stats = json.loads(Path("results/task_14/summary.json").read_text())["stats"]
    assert stats["offset"]["positions"] == 3638
    assert stats["orientation"] == {"stable_poses":132,"invariant_settings":0}
    for name, expected in zip(("contact","full","offset"),
                              ((.91880,.08118),(.74971,.24945),(.58424,.41515))):
        actual = [stats["matched"][name+"_"+k] for k in ("common","diameter")]
        np.testing.assert_allclose(actual,expected,rtol=0,atol=5e-6)
    audit = json.loads((DATA/"independent.json").read_text())
    assert sum(x["centers"]*3 for x in audit.values()) == 46452
    assert sum(sum(x["strict_contractions"]) for x in audit.values()) == 31149
    assert max(x["max_excess"] for x in audit.values()) < 1e-12
    b = compare([(.5,1.)])
    np.testing.assert_allclose([b["exact_probability"],b["wkb_probability"]],
                               [.02354712,.00595713],rtol=0,atol=5e-9)
    cases = json.loads((DATA/"balance.json").read_text())
    assert len(cases)==42
    hbar = 6.62607015e-34/(2*np.pi*1.602176634e-19)
    for row in cases:
        ref = factors(row["d_eV"],row["T_K"])
        actual = np.asarray(row["rates_per_s"])*hbar/row["width_eV"]
        np.testing.assert_allclose(actual,ref,rtol=1e-11,atol=0)
    assert np.max(np.abs([r["relative_error"] for r in cases])) < 3.67e-15
    support = json.loads((DATA/"support.json").read_text())
    assert len(support)==612
    for r in support:
        assert allowed(float.fromhex(r["source_hex"]),r["unit"],r["detuning_eV"])==r["source"]
        assert allowed(float.fromhex(r["si_hex"]),"S",r["detuning_eV"])==r["scaled"]
    assert sum(x["source"]!=x["scaled"] for x in support)==2
    assert sum(x["solver"] and not x["scaled"] for x in support)==160
    base = Path("benchmarks/synthetic/task_11")
    with TemporaryDirectory() as tmp:
        out = Path(tmp)/"example"
        summary = paired("benchmarks/structures/6IQZ/6IQZ.pdb",base/"footprint.csv",
                         base/"profile.json",out,threshold=.5,disk=(0.,0.,.35),
                         target_row=9342,surface=base/"surface.json",contacts=True)
        paths = json.loads((out/"graph.json").read_text())["trace"]["routes_by_source"]
        assert len(summary["poses"]) == summary["counts"]["connected"] == 54
        assert len(paths)==12
        for idx,label,hops in [(0,"A:LYS408",4),(-1,"A:VAL384",5)]:
            pose = summary["poses"][idx]
            result = paths[str(pose["source"])]["minimum"]
            assert (pose["entry_label"],result["hops"],result["count"])==(label,hops,2)
    print("Article checks passed. Optional solver outputs were read from synthetic records.")


if __name__=="__main__":
    verify()
