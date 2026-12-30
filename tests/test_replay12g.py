"""Fast dependency checks for the isolated 11J reconstruction."""
from pathlib import Path

from benchmarks.replay12g import MODULES, local_files


def test_generated_inputs_precede_consumers():
    order = {name: i for i, name in enumerate(MODULES)}
    assert len(order) == len(MODULES)
    assert {"maps11g", "probe11h", "area11h", "visible11h", "weights11i",
            "edges11j", "shaft11j", "heterogeneous11j", "compare11j"} <= order.keys()
    for producer, consumer in [
        ("area11h", "visible11h"),
        ("probe11h", "visible11h"),
        ("visible11h", "weights11i"),
        ("weights11i", "edges11j"),
        ("probe11h", "compare11j"),
    ]:
        assert order[producer] < order[consumer]


def test_local_closure_covers_transitive_sources_without_cached_results():
    files = local_files()
    assert files == sorted(set(files))
    assert all(p.is_file() and not p.is_absolute() and ".." not in p.parts for p in files)
    assert {Path("benchmarks", name + ".py") for name in MODULES} <= set(files)
    assert {Path(name) for name in [
        "benchmarks/tip11h.py", "benchmarks/distance11i.py", "benchmarks/rim11i.py",
        "qcore_identity.py", "qcore_channels.py", "qcore_workflow.py",
    ]} <= set(files)
    assert {p for p in files if p.suffix != ".py"} == {
        Path("benchmarks/structures/6IQZ/6IQZ.pdb")
    }
