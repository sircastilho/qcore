"""Adversarial contact and selected-site controls."""
from math import dist, inf, nextafter
from types import SimpleNamespace
import pytest

from qcore_channels import build_graph, routes


def atom(seq, pos, altloc=""):
    return SimpleNamespace(id=seq, nome="CB", deposited_element="C", cadeia="A",
                           polymer=True, sequencia=seq, residuo="ALA", icode="",
                           x=pos, y=pos, z=pos, altloc=altloc)


@pytest.mark.parametrize("direction", [-inf, 0, inf])
def test_nonbonded_cutoff_matches_reported_distance(direction):
    d = dist((0,0,0), (1,1,1))
    cutoff = nextafter(d,direction) if direction else d
    graph = build_graph([atom(1,0), atom(100,1)], cutoff=cutoff)
    if direction == -inf:
        assert not graph["edges"]
    else:
        assert routes(graph,0,1)["minimum"]["hops"] == 1
        assert graph["edges"][0]["tags"] == ["contact"]
        assert graph["edges"][0]["distance"] == d


def test_reject_shared_and_specific_copy_of_same_atom():
    # The residue selector drops a shared site superseded by the chosen alternate.
    with pytest.raises(ValueError, match="Duplicate selected atom site"):
        build_graph([atom(1,0), atom(1,3,"A"), atom(100,4)])
