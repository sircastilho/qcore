"""Absent structural B factors must remain distinct from deposited zeros."""
import pytest
import qcore
import qcore_studio
from qcore_identity import read_structure


@pytest.fixture(params=[qcore, qcore_studio])
def sample(request):
    api = request.param
    text = "".join(
        f"ATOM  {i:5d} {name:4s} ALA A   1       1.000   2.000   3.000  1.00{value}           C\n"
        for i,(name,value) in enumerate([(" CA ","      "),(" CB ","  0.00"),(" C  "," 20.00")],1))
    return api, api.converter_estrutura_para_atomos(read_structure(text,"pdb","demo"))


@pytest.mark.parametrize("mode",["residue_summary","chain_summary"])
def test_available_only(sample,mode):
    api, atoms = sample
    row = api._build_export_rows(atoms,mode)[0]
    assert row["B-factor_médio"] == row["B-factor_std"] == 10
    assert row["bfactor_count"] == 2
    assert api._build_export_rows(atoms[:1],mode)[0]["B-factor_médio"] is None


def test_filter(sample):
    api, atoms = sample
    assert api._apply_export_filters(atoms,set(),set(),None,set(),set(),(0,0),None)==[atoms[1]]
    assert "B-factor mean: unavailable" in api._grid_summary(atoms[:1])


@pytest.mark.parametrize("fmt",["pdb","cif"])
def test_roundtrip(sample,tmp_path,fmt):
    api, atoms = sample
    path = tmp_path/f"test.{fmt}"
    getattr(api,"_export_atoms_"+fmt)(atoms,str(path))
    rows = read_structure(path.read_text(),fmt,"roundtrip").rows
    assert [r["b_factor"] for r in rows] == [None,0,20]


def test_no_false_color_success(sample,monkeypatch):
    api, atoms = sample
    monkeypatch.setattr(api,"pymol_available",False)
    assert api.colorir_por_bfactor("demo",atoms) is False
    assert api.colorir_por_bfactor("demo",atoms[1:]) is False
