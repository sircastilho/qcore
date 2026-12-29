"""Independent exhaustive path oracle and geometric witness controls."""
from itertools import permutations
import json
from pathlib import Path
from random import Random
from types import SimpleNamespace

import pytest

from qcore_channels import build_graph, routes
from qcore_identity import read_structure, selected_rows


def test_simple_paths_and_deletions():
    rng = Random(1201)
    for _ in range(24):
        edges = {(u,v) for v in range(7) for u in range(v) if rng.random() < .45}
        graph = dict(nodes=[dict(id=i) for i in range(7)],
                     edges=[dict(u=u,v=v) for u,v in edges])
        expected = []
        for length in range(6):
            for middle in permutations(range(1,6),length):
                path = [0,*middle,6]
                if all(tuple(sorted(pair)) in edges for pair in zip(path,path[1:])):
                    expected.append(path)
        result = routes(graph,0,6,k=8)
        assert result['paths'] == expected[:8]
        shortest = [p for p in expected if len(p)==len(expected[0])]
        m=result['minimum']
        assert m['count']==len(shortest)
        assert m['hops']==(len(shortest[0])-1 if shortest else None)
        assert m['through']=={i:sum(i in path for path in shortest)
                              for i in range(1,6) if any(i in path for path in shortest)}
        assert routes(graph,0,6,k=1)['minimum']==m
        for node, count in result['recurrence'].items():
            assert count == sum(node in p for p in expected[:8])
            remaining = [p for p in expected if node not in p]
            assert result['sensitivity'][node] == (len(remaining[0])-1 if remaining else None)
            assert routes(graph,0,6,excluded=[node])['paths'] == remaining[:5]


def site(i, name, element, residue, seq, x, chain='A'):
    return SimpleNamespace(id=i, nome=name, deposited_element=element, cadeia=chain, polymer=True,
                           sequencia=seq, residuo=residue, icode='', x=x, y=0., z=0.)


def test_tags_and_roles():
    atoms = [site(0,'SG','S','CYS',1,0),site(1,'SG','S','CYS',2,2),
             site(2,'C','C','CYS',1,10),site(3,'N','N','CYS',2,11.3),
             site(4,'O','O','HOH',4,14.3),site(5,'CD1','C','PHE',5,20),
             site(6,'CE2','C','TYR',6,23),site(7,'CU','C','TYR',6,25),
             site(8,'CU','CU','HEM',7,35),site(9,'ZN','ZN','HEM',7,37)]
    graph = build_graph(atoms)
    assert sum(n['kind']=='metal' for n in graph['nodes']) == 2
    witnesses = {k:set(w['indices']) for e in graph['edges'] for k,w in e['witnesses'].items()}
    assert witnesses['peptide_candidate']=={2,3}
    assert witnesses['disulfide_candidate']=={0,1}
    assert witnesses['aromatic_contact']=={5,6}
    assert witnesses['polar_candidate']=={3,4}
    assert witnesses['metal_proximity']=={8,9}
    dry = build_graph(atoms,include_water=False)
    assert sorted(i for n in dry['nodes'] for i in n['indices']) == [0,1,2,3,5,6,7,8,9]
    assert not any('water' in e['tags'] for e in dry['edges'])
    for invalid in [[],atoms*2]:
        with pytest.raises(ValueError):
            build_graph(invalid)
    atoms[-1].modelo = 2
    with pytest.raises(ValueError):
        build_graph(atoms)


@pytest.mark.parametrize('fmt',['pdb','cif'])
def test_annotations_survive_tight_cutoff(fmt):
    p = Path('benchmarks/synthetic/task_03/metal_environments.'+fmt)
    s = read_structure(p.read_text(),fmt,p.name)
    graph = build_graph([SimpleNamespace(**a) for a in selected_rows(s)],cutoff=.1)
    assert any(e['distance'] == 7 and e['records'] for e in graph['edges'])
    assert all('deposited' in e['tags'] and 'contact' not in e['tags'] for e in graph['edges'])
    json.dumps(graph,allow_nan=False)
    for kwargs in [dict(k=0),dict(excluded=[0]),dict(k=True)]:
        with pytest.raises(ValueError):
            routes(graph,0,1,**kwargs)


def test_conformers_and_insertion_codes():
    sites = [site(0,'CA','C','ALA',1,0), site(1,'CB','C','ALA',1,1)]
    sites[0].altloc, sites[1].altloc = 'A','B'
    with pytest.raises(ValueError,match="Mixed conformers"):
        build_graph(sites)
    sites[1].icode='A'
    assert len(build_graph(sites)['nodes'])==2
