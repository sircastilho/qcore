"""Synthetic heavy-atom traces through fixed contact witnesses."""
from types import SimpleNamespace

import pytest

from qcore_channels import build_graph
from qcore_continuity import trace_route


def chain(middle="ALA", names=("N", "CA", "C")):
    atoms = [SimpleNamespace(id=i+1, nome=name, deposited_element=name[0],
                             cadeia="A", polymer=True, sequencia=seq,
                             residuo=middle if seq == 2 else "ALA",
                             icode="", x=float(i), y=0., z=0.)
             for i, (seq, name) in enumerate([(1, "CA"), *[(2, n) for n in names], (3, "CA")])]
    graph = build_graph(atoms, cutoff=1.1)
    path = [next(n["id"] for n in graph["nodes"] if i in n["indices"])
            for i in (0, 1, len(atoms)-1)]
    return graph, atoms, path


def test_internal_backbone_and_reverse():
    g, a, p = chain()
    for path, sites in [(p, [1, 2, 3]), (p[::-1], [3, 2, 1])]:
        t = trace_route(g, a, path)
        assert t["status"] == "resolved"
        assert t["internal_A"] == t["external_A"] == 2.
        assert t["total_A"] == 4.
        assert t["segments"][1]["indices"] == sites
        assert t["segments"][1]["steps_A"] == [1., 1.]
        assert t["contacts"][0]["indices"][1] == sites[0]
        assert t["contacts"][0]["tags"]


@pytest.mark.parametrize("middle, reason", [("ALA", "standard_heavy_atom_template"),
                                            ("UNK", "unsupported")])
def test_no_imputed_gap(middle, reason):
    t = trace_route(*chain(middle, ("N", "C")))
    assert t["status"] == "unresolved"
    assert t["segments"][1]["provenance"] == reason
    assert t["total_A"] is t["internal_A"] is None
    assert t["external_A"] == 2.


def test_terminal_pin_and_proline_ring():
    g, a, p = chain("PRO", ("N", "CA", "CB", "CG", "CD"))
    # Bend the other arc to avoid an exact length tie in a collinear ring.
    a[2].y = 1.
    g = build_graph(a, cutoff=1.1)
    t = trace_route(g, a, p[1:], start_index=1)
    assert t["segments"][0]["names"] == ["N", "CD"]
    assert t["internal_A"] == 4.
    with pytest.raises(ValueError, match="Terminal"):
        trace_route(g, a, p, end_index=1)
    with pytest.raises(ValueError, match="missing edge"):
        trace_route(g, a, p[::2])
    with pytest.raises(ValueError, match="differ"):
        trace_route(g, a[::-1], p)


def test_distinct_namespace_sites_with_ambiguous_template_name():
    _, atoms, path = chain()
    atoms.append(SimpleNamespace(**vars(atoms[2]), label_atom="OTHER_CA"))
    graph = build_graph(atoms, cutoff=1.1)
    trace = trace_route(graph, atoms, path)
    assert trace["segments"][1]["provenance"] == "ambiguous_atom_names"
    assert trace["total_A"] is None
