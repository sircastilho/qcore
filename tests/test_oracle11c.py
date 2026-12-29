"""Independent atom-pair and plane checks on public and constructed coordinates."""
import json
from types import SimpleNamespace

import numpy as np
import pytest
from scipy.spatial.distance import cdist
from qcore_channels import build_graph
from qcore_contacts import annotate
from qcore_workflow import selection


@pytest.mark.parametrize("angle", [0, 33, 90, 145])
def test_polygon_planes(angle):
    atoms = []
    for i, tilt in enumerate([0, angle]):
        a = np.deg2rad(tilt)
        for j, name in enumerate(["CG","CD1","CE1","CZ","CE2","CD2"]):
            t = j*np.pi/3
            atoms.append(SimpleNamespace(id=len(atoms)+1, nome=name, deposited_element="C",
                cadeia="A", polymer=True, sequencia=1+i, residuo="PHE", icode="", altloc="",
                x=2+np.cos(t), y=4+np.sin(t)*np.cos(a), z=3.25*i+np.sin(t)*np.sin(a)))
    row, = annotate(build_graph(atoms), atoms)
    assert row["ring"]["centroid_distance_A"] == pytest.approx(3.25)
    assert row["ring"]["normal_angle_deg"] == pytest.approx(min(angle,180-angle),abs=2e-6)
    assert row["hydrogen_geometry"] == []


def test_deposited_contacts_against_all_pairs():
    atoms, _ = selection("benchmarks/structures/6IQZ/6IQZ.pdb")
    graph = build_graph(atoms)
    old = json.dumps(graph, sort_keys=True)
    rows = annotate(graph,atoms)
    assert old == json.dumps(graph, sort_keys=True)
    json.dumps(rows,allow_nan=False)
    ref = {(e["u"],e["v"]):e for e in graph["edges"]}
    assert len(rows)==len(ref)==len({(r["u"],r["v"]) for r in rows})
    nodes=graph["nodes"]
    xyz=np.array([(a.x,a.y,a.z) for a in atoms])
    polar=np.array([a.tipo_atomo in {"N","O"} for a in atoms])
    nonpolar=np.array([a.tipo_atomo=="C" and a.nome not in {"C","CA"} and
        a.residuo in {"ALA","VAL","LEU","ILE","MET","PHE","TRP","PRO"} for a in atoms])
    # Independent polar bridge reference from direct water-to-other distances.
    owner={k:n["id"] for n in nodes for k in n["indices"]}
    others=[i for i in owner if polar[i] and nodes[owner[i]]["kind"]!="water"]
    water={}
    for n in nodes:
        if n["kind"]=="water":
            distances=cdist(xyz[n["indices"]],xyz[others])
            water[n["id"]]={owner[others[j]] for j in np.where(
                ((distances>=2.4)&(distances<=3.5)).any(axis=0))[0]}
    seen=False
    for row in rows:
        u,v=row["u"],row["v"]
        e=ref[u,v]
        i,j=nodes[u]["indices"],nodes[v]["indices"]
        d=cdist(xyz[i],xyz[j])
        for key,mask,valid in (("polar",polar,(d>=2.4)&(d<=3.5)),
                                ("nonpolar",nonpolar,(d>0)&(d<=4.0))):
            values=d[valid & np.outer(mask[i],mask[j])]
            if values.size:
                assert row[key]["distance_A"]==pytest.approx(values.min(),abs=1e-11)
                m,n=row[key]["indices"]
                assert m in i and n in j and mask[m] and mask[n]
                assert np.linalg.norm(xyz[m]-xyz[n])==pytest.approx(values.min(),abs=1e-11)
            else:
                assert row[key] is None
        expected=set()
        for w,r in [(u,v),(v,u)]:
            if r in water.get(w,set()):
                expected=water[w]-{r}
        assert row["water_context"]==sorted(expected)
        assert ("water_polar_bridge" in row["categories"])==bool(expected)
        assert row["hydrogen_geometry"]==[]
        if row["ring"]:
            centers,normals=[],[]
            for indices in row["ring"]["indices"]:
                points=xyz[indices]
                centers.append(points.mean(axis=0))
                normals.append(np.linalg.eigh(np.cov(points.T))[1][:,0])
            angle=np.rad2deg(np.arctan2(np.linalg.norm(np.cross(*normals)),abs(np.dot(*normals))))
            assert row["ring"]["normal_angle_deg"]==pytest.approx(angle,abs=1e-7)
            assert row["ring"]["centroid_distance_A"]==pytest.approx(np.linalg.norm(centers[0]-centers[1]))
        if {nodes[u]["label"],nodes[v]["label"]}=={"A:TRP396","A:HIS398"}:
            seen=True
            assert e["records"] and e["distance"]==pytest.approx(1.40,abs=.01)
            assert row["records"]==e["records"] and "deposited" in row["categories"]
            assert row["ring"] and "ring_proximity" in row["categories"]
    assert seen
