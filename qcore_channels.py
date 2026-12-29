"""Unweighted structural connectivity of selected sites, not electron transport.

Nonmetal sites collapse to their canonical residues. Each deposited metal is a
separate vertex even inside a cofactor. Indices refer to input order. Edge tags
are independent screens with their own atom-pair witnesses. Neither protonation
nor aromatic stacking is established. Coordinates and thresholds are in Å.
"""
from collections import Counter, defaultdict, deque
from math import dist, isfinite
from numbers import Real

from scipy.spatial import cKDTree

from qcore_identity import atom_key, residue_key, WATER_COMPONENTS
from qcore_metal import (DEFAULT_PAIR_CUTOFFS, METAL_ELEMENTS, _atom_table,
                         _coordinate, _element, _resolve, identity_record)

RINGS = {
    "PHE": "CG CD1 CD2 CE1 CE2 CZ",
    "TYR": "CG CD1 CD2 CE1 CE2 CZ",
    "HIS": "CG ND1 CD2 CE1 NE2",
    "TRP": "CG CD1 CD2 NE1 CE2 CE3 CZ2 CZ3 CH2",
}
SCREENS = {"peptide_candidate": (1.1, 1.6),
           "disulfide_candidate": (1.8, 2.3),
           "polar_candidate": (2.4, 3.5)}


def _tags(a, b, d):
    x, y = _element(a), _element(b)
    if x in METAL_ELEMENTS or y in METAL_ELEMENTS:
        yield "metal_proximity"
        if d <= DEFAULT_PAIR_CUTOFFS.get((x,y), DEFAULT_PAIR_CUTOFFS.get((y,x), 0)):
            yield "metal_donor_candidate"
        return
    if {x, y} <= {"N", "O"}:
        yield "polar_candidate"
    if (a.cadeia == b.cadeia and getattr(a, "label_chain", None) == getattr(b, "label_chain", None)
            and all(getattr(t, "polymer", False) for t in (a,b))
            and {(a.nome,x), (b.nome,y)} == {("C","C"), ("N","N")}):
        yield "peptide_candidate"
    if all((t.residuo,t.nome,_element(t)) == ("CYS","SG","S") for t in (a,b)):
        yield "disulfide_candidate"
    if all(t.nome in RINGS.get(t.residuo, "").split() for t in (a,b)):
        yield "aromatic_contact"


def build_graph(atoms, *, cutoff=4.0, include_water=True):
    """Screen heavy-atom pairs up to cutoff and retain resolved annotations at any distance.

    Excludes H, D and T from geometric screening. Unknown elements may give
    generic contacts. Each geometric tag uses the global cutoff as an upper
    bound in addition to its own interval. Water exclusion removes its vertices
    but retains the original connection records for provenance.
    """
    atoms = list(atoms)
    if not atoms or len({(residue_key(a).source, residue_key(a).model) for a in atoms}) != 1:
        raise ValueError("Select atoms from exactly one source and model")
    if (not isinstance(cutoff, Real) or isinstance(cutoff, bool)
            or not isfinite(cutoff) or cutoff <= 0 or type(include_water) is not bool):
        raise ValueError("Expected a finite positive cutoff and a Boolean water policy")
    _atom_table(atoms)
    groups = defaultdict(list)
    chosen = {}
    selected_sites = set()
    for i,a in enumerate(atoms):
        site = atom_key(a)
        if site.altloc and chosen.setdefault(site.residue, site.altloc) != site.altloc:
            raise ValueError("Mixed conformers within a residue; supply selected rows")
        identity = site._replace(altloc="")
        if identity in selected_sites:
            raise ValueError("Duplicate selected atom site; supply selected rows")
        selected_sites.add(identity)
        metal = _element(a) in METAL_ELEMENTS
        kind = "metal" if metal else "water" if a.residuo in WATER_COMPONENTS else "residue"
        if kind != "water" or include_water:
            groups[kind, atom_key(a) if metal else residue_key(a)].append(i)
    nodes, owner = [], {}
    for n, ((kind,key),indices) in enumerate(sorted(groups.items(), key=lambda p: repr(p[0]))):
        a = atoms[indices[0]]
        label = f"{a.cadeia}:{a.residuo}{a.sequencia}{a.icode.strip()}"
        if kind == "metal":
            label += ":" + a.nome
        nodes.append(dict(id=n, kind=kind, label=label, indices=indices, key=key._asdict()))
        owner.update(dict.fromkeys(indices,n))
    edges = {}

    def attach(i,j,tags,record=None):
        if i not in owner or j not in owner or owner[i] == owner[j]:
            return
        if owner[i] > owner[j]:
            i,j = j,i
        u,v = owner[i],owner[j]
        d = dist(_coordinate(atoms[i]),_coordinate(atoms[j]))
        edge = edges.setdefault((u,v), dict(u=u,v=v,distance=d,witnesses={},records=[]))
        edge["distance"] = min(edge["distance"], d)
        if record is not None:
            edge["records"].append(record)
        for tag in tags:
            if tag in SCREENS:
                lo,hi = SCREENS[tag]
                if not lo <= d <= hi:
                    continue
            witnesses = edge["witnesses"]
            if tag not in witnesses or d < witnesses[tag]["distance"]:
                witnesses[tag] = dict(indices=[i,j],distance=d)

    heavy = [i for i in owner if _element(atoms[i]) not in {"H","D","T"}]
    if heavy:
        tree = cKDTree([_coordinate(atoms[i]) for i in heavy])
        # Broad-phase cube avoids rounding the squared radius below a boundary
        # pair. The reported Euclidean distance alone decides membership.
        for r,s in sorted(tree.query_pairs(float(cutoff), p=float("inf"))):
            i,j = heavy[r],heavy[s]
            if owner[i] == owner[j]:
                continue
            d = dist(_coordinate(atoms[i]), _coordinate(atoms[j]))
            if 0 < d <= cutoff:
                attach(i,j,["contact", *_tags(atoms[i],atoms[j],d)])
    records = []
    index = {id(a): i for i,a in enumerate(atoms)}
    for record, pair in _resolve(atoms):
        records.append(record)
        if pair:
            attach(index[id(pair[0])], index[id(pair[1])], ["deposited"], len(records)-1)
    ordered = []
    for (u,v),edge in sorted(edges.items()):
        edge["tags"] = sorted(edge["witnesses"])
        if "water" in (nodes[u]["kind"],nodes[v]["kind"]):
            edge["tags"].append("water")
        ordered.append(edge)
    return dict(nodes=nodes, edges=ordered, atoms=[identity_record(a) for a in atoms],
                records=records, cutoff=float(cutoff), units="angstrom", include_water=include_water,
                screens=SCREENS.copy(), metal_cutoffs={f"{x}:{y}": d for (x,y),d in DEFAULT_PAIR_CUTOFFS.items()})


def _shortest(adj, start, end, blocked, banned):
    queue = deque([start])
    parent = {start:None}
    while queue:
        u = queue.popleft()
        if u == end:
            path = []
            while u is not None:
                path.append(u)
                u = parent[u]
            return tuple(reversed(path))
        for v in adj[u]:
            if v not in parent and v not in blocked and (u,v) not in banned:
                parent[v] = u
                queue.append(v)
    return ()


def routes(graph, source, target, *, k=5, excluded=()):
    """Yen's loopless paths, ordered by hop count then node IDs.

    Recurrence counts internal nodes across the returned paths, conditional on
    k and tie order. Sensitivity is the new minimum hop count after deleting
    that internal node from the graph, or None if disconnected. No edge
    carries an electronic weight. Excluded contains node IDs.
    """
    adj = {node["id"]:set() for node in graph["nodes"]}
    blocked = set(excluded)
    if (type(k) is not int or k < 1 or source == target or
            any(type(i) is not int or i not in adj for i in [source,target,*blocked])
            or {source,target} & blocked):
        raise ValueError("Require two distinct active node IDs, known exclusions and positive integer k")
    for edge in graph["edges"]:
        u,v = edge["u"],edge["v"]
        adj[u].add(v)
        adj[v].add(u)
    adj = {u: sorted(vs) for u,vs in adj.items()}
    current = _shortest(adj,source,target,blocked,set())
    accepted, pool = [], set()
    while current:
        accepted.append(current)
        if len(accepted) == k:
            break
        for i in range(len(current)-1):
            prefix = current[:i+1]
            banned = {(p[i],p[i+1]) for p in accepted if len(p)>i+1 and p[:i+1]==prefix}
            suffix = _shortest(adj,current[i],target,blocked.union(current[:i]),banned)
            if suffix:
                pool.add(current[:i]+suffix)
        if not pool:
            break
        current = min(pool,key=lambda p:(len(p),p))
        pool.remove(current)
    counts = Counter(i for p in accepted for i in p[1:-1])
    sensitivity = {}
    for i in counts:
        alternate = _shortest(adj,source,target,blocked | {i},set())
        sensitivity[i] = len(alternate)-1 if alternate else None
    return dict(paths=list(map(list,accepted)), recurrence=dict(counts), sensitivity=sensitivity,
                source=source,target=target,k=k,excluded=sorted(blocked),
                minimum=shortest_summary(graph,source,target,excluded=blocked))


def shortest_summary(graph, source, target, *, excluded=()):
    """Count all minimum-hop paths through each internal vertex without a k cap."""
    blocked = set(excluded)
    adj = {n["id"]: [] for n in graph["nodes"]}
    if (source == target or {source,target} & blocked or
            any(type(i) is not int or i not in adj for i in [source,target,*blocked])):
        raise ValueError("Expected distinct active endpoints and valid node IDs")
    for edge in graph["edges"]:
        u,v = edge["u"],edge["v"]
        if u not in blocked and v not in blocked:
            adj[u].append(v)
            adj[v].append(u)

    def traversal(start):
        queue = deque([start])
        distance, counts = {start:0}, Counter({start:1})
        while queue:
            u = queue.popleft()
            for v in adj[u]:
                if v not in distance:
                    distance[v] = distance[u]+1
                    queue.append(v)
                if distance[v] == distance[u]+1:
                    counts[v] += counts[u]
        return distance, counts

    left, a = traversal(source)
    right, b = traversal(target)
    length = left.get(target)
    through = {i:a[i]*b[i] for i in left.keys() & right.keys()
               if i not in (source,target) and left[i]+right[i] == length}
    return dict(hops=length, count=a[target], through=through,
                obligatory=sorted(i for i,n in through.items() if n == a[target]))
