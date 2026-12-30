"""Geometric continuity for a fixed residue path and fixed closest atom witnesses.

Heavy-atom templates are connectivity hypotheses based on standard PDB names.
Lengths use selected coordinates in angstrom. No atoms, bonds or charges are
added to the input. A resolved trace is not an electronic pathway.
"""
import heapq
from math import dist, fsum, isfinite

from qcore_metal import _coordinate, _element, identity_record

# Adjacent names in each chain are neighbours. Include both ring arcs.
_BACKBONE = "N-CA-C-O C-OXT"
_SIDE = {
    "GLY": "", "ALA": "CA-CB", "CYS": "CA-CB-SG", "SER": "CA-CB-OG",
    "VAL": "CA-CB-CG1 CB-CG2", "THR": "CA-CB-OG1 CB-CG2",
    "ILE": "CA-CB-CG1-CD1 CB-CG2", "LEU": "CA-CB-CG-CD1 CG-CD2",
    "PRO": "CA-CB-CG-CD-N", "MET": "CA-CB-CG-SD-CE",
    "LYS": "CA-CB-CG-CD-CE-NZ", "ARG": "CA-CB-CG-CD-NE-CZ-NH1 CZ-NH2",
    "GLU": "CA-CB-CG-CD-OE1 CD-OE2", "GLN": "CA-CB-CG-CD-OE1 CD-NE2",
    "ASP": "CA-CB-CG-OD1 CG-OD2", "ASN": "CA-CB-CG-OD1 CG-ND2",
    "PHE": "CA-CB-CG-CD1-CE1-CZ-CE2-CD2-CG",
    "TYR": "CA-CB-CG-CD1-CE1-CZ-CE2-CD2-CG CZ-OH",
    "HIS": "CA-CB-CG-ND1-CE1-NE2-CD2-CG",
    "TRP": "CA-CB-CG-CD1-NE1-CE2-CD2-CG CD2-CE3-CZ3-CH2-CZ2-CE2",
}


def _length(atoms, i, j):
    length = dist(_coordinate(atoms[i]), _coordinate(atoms[j]))
    if not isfinite(length):
        raise ValueError("Unrepresentable atomic separation")
    return length


def _internal(node, atoms, src, dst):
    if src == dst:
        return [src], "same_site"
    residue = atoms[src].residuo
    if (residue not in _SIDE or node["kind"] != "residue" or
            getattr(atoms[src], "component_class", "standard_amino_acid") != "standard_amino_acid"):
        return [], "unsupported"
    if len({atoms[i].nome for i in node["indices"]}) != len(node["indices"]):
        return [], "ambiguous_atom_names"
    ids = {atoms[i].nome:i for i in node["indices"]
           if atoms[i].nome and _element(atoms[i]) == atoms[i].nome[0]}
    adj = {i:[] for i in node["indices"]}
    for chain in (_BACKBONE+" "+_SIDE[residue]).split():
        names = chain.split("-")
        for x,y in zip(names,names[1:]):
            if x in ids and y in ids:
                i,j = ids[x],ids[y]
                d = _length(atoms,i,j)
                if d > 0:
                    adj[i].append((j,d))
                    adj[j].append((i,d))
    queue, seen = [(0., (src,))], set()
    while queue:
        length, path = heapq.heappop(queue)
        i = path[-1]
        if i in seen:
            continue
        if i == dst:
            return list(path), "standard_heavy_atom_template"
        seen.add(i)
        for j,d in adj[i]:
            if j not in seen:
                heapq.heappush(queue,(length+d, path+(j,)))
    return [], "standard_heavy_atom_template"


def trace_route(graph, atoms, path, *, start_index=None, end_index=None):
    """Trace from the first contact to the last unless terminal sites are pinned.

    Path contains distinct node IDs. Pin with zero-based atom indices. Choose
    the shortest stored witness per interface, breaking ties by index pair.
    Optimize internal length for those witnesses only. For an unsupported
    traversal or missing connection return null total and preserve all evidence.
    """
    atoms, path = list(atoms), list(path)
    if graph["atoms"] != [identity_record(a) for a in atoms]:
        raise ValueError("Graph and selected atoms differ")
    nodes = graph["nodes"]
    if (len(path)<2 or any(type(i) is not int or not 0<=i<len(nodes) for i in path)
            or len(set(path))!=len(path)):
        raise ValueError("Expected a simple path with at least two known node IDs")
    for site,n in ((start_index,path[0]),(end_index,path[-1])):
        if site is not None and (type(site) is not int or site not in nodes[n]["indices"]):
            raise ValueError("Terminal atom is outside the requested node")
    edges = {(e["u"],e["v"]):e for e in graph["edges"]}
    contacts = []
    for u,v in zip(path,path[1:]):
        e = edges.get(tuple(sorted((u,v))))
        if not e:
            raise ValueError("Route contains a missing edge")
        witnesses = e["witnesses"]
        chosen = min(witnesses.values(),key=lambda w:(w["distance"],w["indices"]))
        i,j = chosen["indices"][::1 if u<v else -1]
        if i not in nodes[u]["indices"] or j not in nodes[v]["indices"]:
            raise ValueError("Contact atom does not match its residue")
        pair = [graph["atoms"][i],graph["atoms"][j]]
        records = [n for n in e["records"] if graph["records"][n]["atoms"] in (pair,pair[::-1])]
        tags = sorted(k for k,w in witnesses.items() if w["indices"]==chosen["indices"])
        d = _length(atoms,i,j)
        contacts.append(dict(indices=[i,j],names=[atoms[i].nome,atoms[j].nome],distance_A=d,
                             tags=tags,records=records,status="resolved" if d else "unresolved"))
    segments = []
    for k,n in enumerate(path):
        src = contacts[k-1]["indices"][1] if k else start_index
        dst = contacts[k]["indices"][0] if k<len(contacts) else end_index
        if src is None:
            src = dst
        if dst is None:
            dst = src
        ids, provenance = _internal(nodes[n],atoms,src,dst)
        lengths = [_length(atoms,i,j) for i,j in zip(ids,ids[1:])]
        segments.append(dict(node=n,entry=src,exit=dst,indices=ids,names=[atoms[i].nome for i in ids],
                             steps_A=lengths,distance_A=fsum(lengths) if ids else None,
                             provenance=provenance,status="resolved" if ids else "unresolved"))
    valid = all(s["indices"] for s in segments)
    internal = fsum(s["distance_A"] for s in segments) if valid else None
    external = fsum(c["distance_A"] for c in contacts)
    ok = valid and all(c["distance_A"] for c in contacts)
    return dict(path=path,status="resolved" if ok else "unresolved",internal_A=internal,
                external_A=external,total_A=external+internal if ok else None,
                start_index=start_index,end_index=end_index,segments=segments,contacts=contacts)
