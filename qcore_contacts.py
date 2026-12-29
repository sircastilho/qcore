"""Geometry-only annotations. Preserve the graph and reference its original atom indices."""
from collections import defaultdict
from math import acos, degrees, dist

import numpy as np

from qcore_channels import RINGS, SCREENS
from qcore_metal import _coordinate, _element, identity_record


def _angle(a, b, unsigned=False):
    scale = np.linalg.norm(a) * np.linalg.norm(b)
    if not scale:
        return None
    cosine = float(a @ b / scale)
    return degrees(acos(np.clip(abs(cosine) if unsigned else cosine, -1., 1.)))


def _plane(indices, atoms, xyz):
    names = RINGS.get(atoms[indices[0]].residuo, "").split()
    by_name = {atoms[i].nome: i for i in indices}
    if not names or not all(n in by_name for n in names):
        return None
    ids = [by_name[n] for n in names]
    if any(_element(atoms[i]) != atoms[i].nome[0] for i in ids):
        return None
    points = xyz[ids]
    center = points.mean(axis=0)
    _, s, axes = np.linalg.svd(points-center, full_matrices=False)
    if s[1] - s[2] <= s[0]*max(points.shape)*np.finfo(float).eps:
        return None
    return ids, center, axes[-1], float(s[-1]/np.sqrt(len(ids)))


def _pair(i, j, d):
    return dict(indices=[i,j], distance_A=d)


def annotate(graph, atoms):
    """Return one descriptor per existing edge. Distances in Å, angles in degrees.

    Hydrogen triplets require a resolved intranode heavy atom–H/D/T record.
    A deposited link alone does not establish donor status. The two-hop water
    screen uses N/O proximity on both legs. Rings require a complete named set
    (one fused plane for TRP). All categories may overlap, including deposited
    covalent links. No electronic weight or noncovalent bond is assigned.
    """
    atoms = list(atoms)
    if graph["atoms"] != [identity_record(a) for a in atoms]:
        raise ValueError("Graph and selected atoms differ in identity, order or metadata")
    nodes = graph["nodes"]
    xyz = np.array([_coordinate(a) for a in atoms], float)
    elements = list(map(_element, atoms))
    water = {n["id"] for n in nodes if n["kind"] == "water"}
    planes, carbons, polar = {}, {}, {}
    for node in nodes:
        u, ids = node["id"], node["indices"]
        planes[u] = _plane(ids, atoms, xyz)
        carbons[u] = [i for i in ids if elements[i] == "C"
                      and atoms[i].residuo in "ALA VAL LEU ILE MET PHE TRP PRO".split()
                      and atoms[i].nome not in {"C","CA"}]
        polar[u] = [i for i in ids if elements[i] in {"N","O"}]
    hydrogen = defaultdict(set)
    if set(elements) & {"H","D","T"}:
        from qcore_metal import _resolve
        index = {id(a): i for i,a in enumerate(atoms)}
        owner = {i:n["id"] for n in nodes for i in n["indices"]}
        for _,pair in _resolve(atoms):
            if pair:
                i,j = [index[id(a)] for a in pair]
                for d,h in ((i,j),(j,i)):
                    if (d in owner and owner[d] == owner.get(h)
                            and elements[d] in {"O","N"} and elements[h] in {"H","D","T"}):
                        hydrogen[d].add(h)
    neighbors = defaultdict(set)
    for e in graph["edges"]:
        u,v = e["u"],e["v"]
        if "polar_candidate" in e["tags"] and (u in water) != (v in water):
            w,r = (u,v) if u in water else (v,u)
            neighbors[w].add(r)
    results = []
    for edge in graph["edges"]:
        u,v = edge["u"],edge["v"]
        categories = ["deposited"] if edge["records"] else []
        entry = dict(u=u,v=v,categories=categories,records=list(edge["records"]),
                     polar=None,hydrogen_geometry=[],ring=None,nonpolar=None,water_context=[])
        results.append(entry)
        if "polar_candidate" in edge["tags"]:
            categories.append("polar_proximity")
            p = edge["witnesses"]["polar_candidate"]
            entry["polar"] = _pair(*p["indices"], p["distance"])
            if (u in water) != (v in water):
                w,r = (u,v) if u in water else (v,u)
                entry["water_context"] = sorted(neighbors[w]-{r})
                if entry["water_context"]:
                    categories.append("water_polar_bridge")
            if hydrogen:
                low,high = SCREENS["polar_candidate"]
                for i in polar[u]:
                    for j in polar[v]:
                        if low <= dist(xyz[i],xyz[j]) <= min(high,graph["cutoff"]):
                            for d,a in ((i,j),(j,i)):
                                for h in sorted(hydrogen.get(d,())):
                                    entry["hydrogen_geometry"].append(dict(indices=[d,h,a],
                                        angle_deg=_angle(xyz[d]-xyz[h],xyz[a]-xyz[h]),
                                        HA_A=dist(xyz[h],xyz[a]),DH_A=dist(xyz[d],xyz[h])))
                if entry["hydrogen_geometry"]:
                    categories.append("explicit_H_geometry")
        if "aromatic_contact" in edge["tags"]:
            categories.append("ring_proximity")
            if planes[u] and planes[v]:
                a,b = planes[u],planes[v]
                categories.append("ring_geometry")
                entry["ring"] = dict(indices=[a[0],b[0]],centroid_distance_A=dist(a[1],b[1]),
                                    normal_angle_deg=_angle(a[2],b[2],True),rms_A=[a[3],b[3]])
        if "contact" in edge["tags"]:
            nearest = min(((dist(xyz[i],xyz[j]),i,j) for i in carbons[u] for j in carbons[v]
                           if np.any(xyz[i] != xyz[j])), default=None)
            if nearest and nearest[0] <= graph["cutoff"]:
                d,i,j = nearest
                entry["nonpolar"] = _pair(i,j,d)
                categories.append("sidechain_carbon")
    return results
