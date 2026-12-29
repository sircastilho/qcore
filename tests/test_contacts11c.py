"""Explicit connectivity, incomplete geometry and CLI evidence."""
import json
from types import SimpleNamespace
import pytest
from qcore_contacts import annotate
from qcore_channels import build_graph
from qcore_identity import read_structure,selected_rows
from qcore_workflow import main

DATA="""ATOM      1  N   GLY A   1       0.000   0.000   0.000  1.00 20.00           N
ATOM      2  H   GLY A   1       1.000   0.000   0.000  1.00 20.00           H
ATOM      3  O   GLY A  42       3.000   0.000   0.000  1.00 20.00           O
"""


@pytest.mark.parametrize("bond",[False,True])
def test_explicit_hydrogen_record(tmp_path,bond):
    pdb=tmp_path/"test.pdb"
    pdb.write_text(DATA+("CONECT    1    2\n" if bond else "")+"END\n")
    main(["channels",str(pdb),str(tmp_path/"graph.json"),"--contacts"])
    data=json.loads((tmp_path/"graph.json").read_text())
    row,=data["contact_evidence"]
    assert row["polar"]["distance_A"]==3
    if bond:
        h,=row["hydrogen_geometry"]
        assert (h["DH_A"],h["HA_A"],h["angle_deg"])==(1,2,180)
    else:
        assert not row["hydrogen_geometry"]


def test_incomplete_rings_and_reordered_inputs():
    atoms=[SimpleNamespace(**r) for r in selected_rows(read_structure(
        "\n".join(line[:12]+" CG  "+name+line[20:76]+" C" for line,name in zip(DATA.splitlines()[::2],("PHE","TYR")))+"\n","pdb","test"))]
    g=build_graph(atoms)
    row,=annotate(g,atoms)
    assert row["ring"] is None and "ring_proximity" in row["categories"]
    with pytest.raises(ValueError):
        annotate(g,atoms[::-1])


def test_carbon_pair_exclusion_retains_independent_atom_contact():
    from benchmarks.contact11c import remaining_pair
    from qcore_workflow import selection
    from math import dist
    atoms,_=selection("benchmarks/structures/6IQZ/6IQZ.pdb")
    atoms=[a for a in atoms if a.cadeia=="A" and a.sequencia in {407,409,432} and a.component_class=="standard_amino_acid"]
    graph=build_graph(atoms)
    labels=[n["label"] for n in graph["nodes"]]
    for start,expected in (("A:PHE407",True),("A:VAL409",False)):
        e=next(e for e in graph["edges"] if {labels[e["u"]],labels[e["v"]]}=={start,"A:VAL432"})
        assert remaining_pair(e,graph,atoms) is expected
    a,= [a for a in atoms if a.sequencia==407 and a.nome=="CZ"]
    b,= [a for a in atoms if a.sequencia==432 and a.nome=="N"]
    assert dist((a.x,a.y,a.z),(b.x,b.y,b.z))==pytest.approx(3.9013,abs=5e-5)
