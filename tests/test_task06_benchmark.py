"""Offline integration checks with independent serial membership sets."""
from collections import Counter
import pytest
import numpy as np
from benchmarks.task_06_validate import (PDB,CIF,load,site,selections,evaluate,owners,
                                          bounds,reference,baseline)


@pytest.fixture(scope="module")
def inputs():
    pdb=load(PDB)
    return pdb,load(CIF),{site(a):int(a.source_serial) for a in pdb},reference(),baseline()


@pytest.mark.parametrize("name,ny",[(s,n) for s in ("all","A") for n in (5,6)])
def test_memberships(inputs,name,ny):
    pdb,cif,serial,ref,old=inputs
    key=f"{name}_{ny}"
    atoms=selections(pdb)[name]
    result=evaluate(atoms,ny,serial)
    assert result==evaluate(selections(cif)[name],ny,serial)
    assert result["occupied"]==len(result["cells"])==5*ny
    assert Counter(i for c in result["cells"] for i in c["geometric_serials"])==Counter(int(a.source_serial) for a in atoms)
    for c in result["cells"]:
        g,e=ref[key][c["index"]]
        assert c["geometric_serials"]==sorted(g)
        assert c["expanded_serials"]==sorted(e)
        assert g<=e
    current=owners(result)
    before=owners(old[key])
    assert current.keys()==before.keys()
    assert {i for i in current if current[i]!=tuple(before[i])}==({458} if ny==6 else set())
    assert old[key]["expanded"]-result["expanded"]==(7 if ny==6 else 0)


@pytest.mark.parametrize("ny",[5,6])
def test_selection_box(inputs,ny):
    pdb,_,serial,_,_=inputs
    a=selections(pdb)["A"]
    whole=owners(evaluate(pdb,ny,serial))
    fixed=owners(evaluate(a,ny,serial,bounds(pdb)))
    local=owners(evaluate(a,ny,serial))
    assert all(fixed[i]==whole[i] for i in fixed)
    assert sum(local[i]!=whole[i] for i in local)==790
    assert [whole[i] for i in (4431,4432,4433,4434)]==[(2,1,0)]+[(2,2,0)]*3
    assert [local[i] for i in (4433,4434)]==[(1,2,0)]*2


def test_precision_isolation(inputs):
    pdb,_,serial,_,_=inputs
    from copy import copy
    rounded=[copy(a) for a in pdb]
    for a in rounded:
        a.x,a.y,a.z=map(lambda x:float(np.float32(x)),(a.x,a.y,a.z))
    assert owners(evaluate(rounded,6,serial))[458]==(3,2,0)
    assert owners(evaluate(pdb,6,serial))[458]==(3,3,0)


@pytest.mark.parametrize("name,n,total,multi",[("protein_cu",5,4257,250),("protein_cu",6,4257,269),
                                                ("dry",5,4322,240),("dry",6,4322,263)])
def test_local_reference_totals(inputs,name,n,total,multi):
    pdb,_,serial,_,_=inputs
    data=evaluate(selections(pdb)[name],n,serial)
    assert data["atoms"]==total
    assert data["multi_polymer"]==multi
