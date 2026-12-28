"""Metal environments, deposited connectivity and geometric candidates.

Screening radii are operational search parameters, not bond assignments.
Canonical identities and selected model/conformer scope come from TASK 02.
"""
from collections import defaultdict
from dataclasses import dataclass, field
from itertools import combinations, permutations
import json
import math
from pathlib import Path

import numpy as np

from qcore_identity import atom_key, identity_record as structural_record, residue_key
from qcore_spatial import partition_atoms

METAL_ELEMENTS = frozenset("""
LI NA K RB CS FR BE MG CA SR BA RA SC TI V CR MN FE CO NI CU ZN Y ZR NB MO TC
RU RH PD AG CD HF TA W RE OS IR PT AU HG AL GA IN SN TL PB BI PO LA CE PR ND
PM SM EU GD TB DY HO ER TM YB LU AC TH PA U NP PU AM CM BK CF ES FM MD NO LR
RF DB SG BH HS MT DS RG CN NH FL MC LV
""".split())
KNOWN_NONMETAL_ELEMENTS = frozenset("""
H D T HE B C N O F NE SI P S CL AR GE AS SE BR KR SB TE I XE AT RN TS OG
""".split())
# Broad, deliberately permissive atom-centre distance screens in angstroms.
DEFAULT_PAIR_CUTOFFS = {
    (metal, donor): radius
    for metal, radii in {
        "CU": {"N": 2.6, "O": 2.6, "S": 2.7, "SE": 2.8},
        "ZN": {"N": 2.6, "O": 2.6, "S": 2.7, "SE": 2.9},
        "FE": {"N": 2.5, "O": 2.5, "S": 2.7, "SE": 2.9},
        "MG": {"N": 2.6, "O": 2.5, "S": 2.8},
        "MN": {"N": 2.7, "O": 2.7, "S": 2.9},
        "CO": {"N": 2.6, "O": 2.6, "S": 2.8},
        "NI": {"N": 2.6, "O": 2.6, "S": 2.8},
        "CA": {"N": 3.1, "O": 3.0, "S": 3.2},
        "NA": {"N": 3.2, "O": 3.1},
        "K": {"N": 3.6, "O": 3.6},
    }.items()
    for donor, radius in radii.items()
}


@dataclass
class CoordinationCriteria:
    """Pair-specific first-shell screens and broader descriptive searches."""

    pair_cutoffs: dict = field(default_factory=lambda: dict(DEFAULT_PAIR_CUTOFFS))
    secondary_margin: float = 1.0
    metal_proximity: float = 4.0
    geometry_rms_limit: float = 15.0
    neighbor_search_radius: float = 5.0

    def __post_init__(self):
        clean = {}
        for pair, radius in self.pair_cutoffs.items():
            if len(pair) != 2:
                raise ValueError("Each cutoff key must be (metal, donor).")
            metal, donor = (symbol.strip().upper() for symbol in pair)
            radius = float(radius)
            if metal not in METAL_ELEMENTS or donor not in KNOWN_NONMETAL_ELEMENTS or not math.isfinite(radius) or radius <= 0:
                raise ValueError("Metal-donor cutoffs require supported metals, known nonmetal donors and positive finite radii.")
            clean[(metal, donor)] = radius
        self.pair_cutoffs = clean
        for name in ("secondary_margin", "metal_proximity", "geometry_rms_limit", "neighbor_search_radius"):
            value = float(getattr(self, name))
            if not math.isfinite(value) or value < 0:
                raise ValueError(f"{name} must be finite and nonnegative.")
            setattr(self, name, value)

    def as_record(self):
        return {
            "pair_cutoffs": [{"metal": m, "donor": d, "distance": v}
                             for (m, d), v in sorted(self.pair_cutoffs.items())],
            "secondary_margin": self.secondary_margin,
            "metal_proximity": self.metal_proximity,
            "neighbor_search_radius": self.neighbor_search_radius,
            "geometry_rms_limit": self.geometry_rms_limit,
            "units": {"distance": "angstrom", "angle": "degree"},
            "interpretation": "configurable geometric screens, no established chemical bond",
        }


def _element(atom):
    return (getattr(atom, "deposited_element", getattr(atom, "tipo_atomo", "")) or "").strip().upper()


def identity_record(atom):
    return {**structural_record(atom), "deposited_element": _element(atom)}


def _scope(atom):
    return getattr(atom, "source_id", ""), getattr(atom, "modelo", 0)


def _coordinate(atom):
    return (atom.x, atom.y, atom.z)


def _distance(a, b):
    return math.dist(_coordinate(a), _coordinate(b))


def _atom_table(atoms):
    table = {}
    for atom in atoms:
        key = atom_key(atom)
        if key in table:
            raise ValueError("Duplicate canonical atom identity in selected universe.")
        if not all(math.isfinite(value) for value in _coordinate(atom)):
            raise ValueError("Nonfinite coordinates in selected universe.")
        table[key] = atom
    return table


def identify_metals(atoms):
    """Return atoms with a deposited element belonging to the metal set."""
    return [atom for atom in atoms if _element(atom) in METAL_ELEMENTS]


def _pdb_partner(line, second=False):
    offset = 30 if second else 0
    return {
        "atom": line[12 + offset:16 + offset].strip(),
        "altloc": line[16 + offset:17 + offset].strip(),
        "component": line[17 + offset:20 + offset].strip(),
        "chain": line[21 + offset:22 + offset].strip(),
        "sequence": line[22 + offset:26 + offset].strip(),
        "insertion": line[26 + offset:27 + offset].strip(),
    }


def _pdb_matches(atom, spec):
    if "serial" in spec:
        return str(getattr(atom, "source_serial", atom.id)).strip() == spec["serial"]
    return (
        atom.nome == spec["atom"] and atom.residuo == spec["component"]
        and atom.cadeia == spec["chain"] and str(atom.sequencia) == spec["sequence"]
        and atom.icode.strip() == spec["insertion"] and atom.altloc.strip() == spec["altloc"]
    )


def _cif_matches(atom, spec):
    raw = getattr(atom, "cif_identifiers", None) or {}
    return all(str(raw.get(field) or "").strip() == value for field, value in spec.items())


def _is_identity_symmetry(symmetry):
    return not symmetry or symmetry in {".", "?", "1555", "1_555"}


def _pdb_records(connectivity):
    for number, record in enumerate(connectivity, 1):
        kind = record.get("record")
        raw = record.get("raw", "")
        if kind == "LINK":
            partners = [_pdb_partner(raw), _pdb_partner(raw, True)]
            symmetry = [raw[59:65].strip(), raw[66:72].strip()]
            yield kind, number, partners, symmetry, raw
        elif kind == "SSBOND":
            partners = [
                {"atom": "SG", "altloc": "", "component": raw[11:14].strip(),
                 "chain": raw[15:16].strip(), "sequence": raw[17:21].strip(),
                 "insertion": raw[21:22].strip()},
                {"atom": "SG", "altloc": "", "component": raw[25:28].strip(),
                 "chain": raw[29:30].strip(), "sequence": raw[31:35].strip(),
                 "insertion": raw[35:36].strip()},
            ]
            yield kind, number, partners, [raw[59:65].strip(), raw[66:72].strip()], raw
        elif kind == "CONECT":
            # Each five-column target is a separate annotation, not a bond-order assignment.
            serial = raw[6:11].strip()
            for offset in range(11, min(len(raw), 31), 5):
                target = raw[offset:offset + 5].strip()
                if serial and target:
                    yield kind, number, [{"serial": serial}, {"serial": target}], [], raw


def _cif_records(connectivity):
    def value(column, i):
        values = connectivity.get(f"_struct_conn.{column}", [])
        return str(values[i]).strip() if i < len(values) else ""

    count = max((len(values) for values in connectivity.values()), default=0)
    for i in range(count):
        partners = []
        for side in ("ptnr1", "ptnr2"):
            spec = {}
            for prefix in ("auth", "label"):
                for role in ("asym", "seq", "comp", "atom"):
                    field = f"{prefix}_{role}_id"
                    supplied = value(f"{side}_{field}", i)
                    if supplied not in {"", ".", "?"}:
                        spec[field] = supplied
            for column, field in ((f"pdbx_{side}_label_alt_id", "label_alt_id"),
                                  (f"pdbx_{side}_PDB_ins_code", "pdbx_PDB_ins_code"),
                                  (f"pdbx_{side}_PDB_model_num", "pdbx_PDB_model_num")):
                supplied = value(column, i)
                if supplied not in {"", ".", "?"}:
                    spec[field] = supplied
            partners.append(spec)
        row = {key: values[i] for key, values in connectivity.items() if i < len(values)}
        yield value("conn_type_id", i) or "struct_conn", i + 1, partners, [
            value("ptnr1_symmetry", i), value("ptnr2_symmetry", i)], row


def _resolve(atoms):
    """Resolve records within each represented source/model scope."""
    scopes = defaultdict(list)
    for atom in atoms:
        scopes[_scope(atom)].append(atom)
    entries = []
    for scope, members in scopes.items():
        metadata = getattr(members[0], "source_metadata", None) or {}
        connectivity = metadata.get("connectivity", [])
        is_cif = isinstance(connectivity, dict)
        matcher = _cif_matches if is_cif else _pdb_matches
        entries_iterator = _cif_records(connectivity) if is_cif else _pdb_records(connectivity)
        for kind, ordinal, specs, symmetry, raw in entries_iterator:
            matches = [[atom for atom in members if spec and matcher(atom, spec)]
                       for spec in specs]
            if any(not _is_identity_symmetry(value) for value in symmetry):
                status, reason = "unresolved", "nonidentity symmetry requires a separate coordinate transform"
            elif any(len(group) > 1 for group in matches):
                status, reason = "ambiguous", "endpoint has multiple selected identities"
            elif any(len(group) != 1 for group in matches):
                status, reason = "unresolved", "endpoint absent from selected model/conformer or missing identifiers"
            elif matches[0][0] is matches[1][0]:
                status, reason = "ambiguous", "self-link"
            else:
                status, reason = "resolved", None
            endpoints = [group[0] for group in matches] if status == "resolved" else []
            entries.append(({
                "source": scope[0], "model": scope[1], "record": kind, "record_ordinal": ordinal,
                "raw": raw, "endpoint_specs": specs, "symmetry": symmetry,
                "status": status, "reason": reason,
                "atoms": [identity_record(a) for a in endpoints],
                "endpoint_matches": [[identity_record(a) for a in group] for group in matches],
                "distance": _distance(*endpoints) if endpoints else None,
            }, endpoints))
    return entries


def resolve_connectivity(atoms):
    """Return deposited records with explicit resolution/provenance status."""
    atoms = list(atoms)
    _atom_table(atoms)
    return [record for record, _ in _resolve(atoms)]


# Columns are ideal unit-vector directions; scores depend on the angle matrix,
# not a fitted rotation, the coordinate origin, or atom input ordering.
SQRT3 = math.sqrt(3)
IDEALS = {
    "linear": [[1, 0, 0], [-1, 0, 0]],
    "trigonal_planar": [[1, 0, 0], [-.5, SQRT3 / 2, 0], [-.5, -SQRT3 / 2, 0]],
    "tetrahedral": [[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]],
    "square_planar": [[1, 0, 0], [0, 1, 0], [-1, 0, 0], [0, -1, 0]],
    "trigonal_bipyramidal": [[1, 0, 0], [-.5, SQRT3 / 2, 0], [-.5, -SQRT3 / 2, 0], [0, 0, 1], [0, 0, -1]],
    "square_pyramidal": [[1, 0, 0], [0, 1, 0], [-1, 0, 0], [0, -1, 0], [0, 0, 1]],
    "octahedral": [[1, 0, 0], [0, 1, 0], [-1, 0, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]],
}


def _angle_matrix(vectors):
    if vectors.ndim != 2 or vectors.shape[1] != 3:
        raise ValueError("Each donor vector must have three components.")
    norms = np.linalg.norm(vectors, axis=1)
    if np.any(~np.isfinite(norms)) or np.any(norms <= 0):
        raise ValueError("Angles require finite nonzero metal-donor vectors.")
    unit = vectors / norms[:, None]
    return np.rad2deg(np.arccos(np.clip(unit @ unit.T, -1, 1)))


def classify_geometry(vectors, rms_limit=15.0):
    """Return ranked angle RMS values for complete matching site counts."""
    if not math.isfinite(rms_limit) or rms_limit < 0:
        raise ValueError("rms_limit must be finite and nonnegative.")
    vector_list = list(vectors)
    n = len(vector_list)
    possible = {name: ideal for name, ideal in IDEALS.items() if len(ideal) == n}
    if not possible:
        return {"status": "unsupported_coordination_count", "classification": None, "rankings": [],
                "competing_classifications": []}
    observed = _angle_matrix(np.asarray(vector_list, dtype=float))
    upper = np.triu_indices(n, 1)
    rankings = []
    for name, ideal_vectors in possible.items():
        reference = _angle_matrix(np.asarray(ideal_vectors, dtype=float))
        score = min(
            float(np.sqrt(np.mean((observed[upper] - reference[np.ix_(perm, perm)][upper]) ** 2)))
            for perm in permutations(range(n))
        )
        rankings.append({"geometry": name, "rms_angle_degrees": score})
    rankings.sort(key=lambda row: (row["rms_angle_degrees"], row["geometry"]))
    competing = [row["geometry"] for row in rankings if row["rms_angle_degrees"] <= rms_limit]
    status = "candidate" if len(competing) == 1 else ("competing_candidates" if competing else "distorted_or_incomplete")
    return {"status": status, "classification": competing[0] if len(competing) == 1 else None,
            "rankings": rankings, "competing_classifications": competing}


def _fragment(center_atom, seeds, atoms, neighbor_radius):
    seed_residues = {residue_key(atom) for atom in [center_atom, *seeds]}
    if neighbor_radius:
        seed_atoms = [atom for atom in atoms if residue_key(atom) in seed_residues]
        seed_residues.update(
            residue_key(atom) for atom in atoms if _scope(atom) == _scope(center_atom)
            and any(_distance(atom, seed) <= neighbor_radius for seed in seed_atoms)
        )
    return [atom for atom in atoms if residue_key(atom) in seed_residues]


def _key_from_identity(record):
    from qcore_identity import ResidueKey, AtomKey
    return AtomKey(ResidueKey(**record["residue_key"]), record["atom_name"],
                   record["altloc"], record["author_atom"], record["label_atom"])


def extract_environment(atoms, center, neighbor_radius=0.0):
    """Extract selected, complete residues from an analysis center record."""
    if not math.isfinite(neighbor_radius) or neighbor_radius < 0:
        raise ValueError("neighbor_radius must be finite and nonnegative.")
    atoms = list(atoms)
    table = _atom_table(atoms)
    metal = table[_key_from_identity(center["metal"])]
    seeds = [table[_key_from_identity(row["atom"])] for row in center["neighbors"]
             if "deposited_connectivity" in row["evidence"] or row["shell"] in {"first", "secondary"}]
    return _fragment(metal, seeds, atoms, neighbor_radius)


def _coordination_geometry(metal, donors, rms_limit):
    vectors = [[getattr(atom, axis) - getattr(metal, axis) for axis in "xyz"] for atom in donors]
    if any(math.hypot(*vector) == 0 for vector in vectors):
        return {"status": "coincident_donor", "classification": None, "rankings": [],
                "competing_classifications": [], "angles": []}
    if len(vectors) < 2:
        return {**classify_geometry(vectors, rms_limit), "angles": []}
    angles = _angle_matrix(np.asarray(vectors, dtype=float))
    return {
        **classify_geometry(vectors, rms_limit),
        "angles": [{"donors": [identity_record(donors[i]), identity_record(donors[j])],
                    "angle_degrees": float(angles[i, j])} for i, j in combinations(range(len(donors)), 2)],
    }


def analyze_metals(atoms, *, criteria=None, grids=None, neighbor_radius=0.0):
    """Describe metal-centred structural environments in a selected universe."""
    atoms = list(atoms)
    table = _atom_table(atoms)
    criteria = criteria if criteria is not None else CoordinationCriteria()
    if not math.isfinite(neighbor_radius) or neighbor_radius < 0:
        raise ValueError("neighbor_radius must be finite and nonnegative.")
    metals = identify_metals(atoms)
    records = _resolve(atoms)
    annotated = defaultdict(list)
    for record, endpoints in records:
        if endpoints:
            a, b = map(atom_key, endpoints)
            annotated[frozenset((a, b))].append(record)
    owners = None
    grid_record = None
    if grids is not None:
        grids = list(grids)
        owners = {atom_key(atom): cell for cell, members in partition_atoms(atoms, grids).items()
                  for atom in members}
        grid_record = {axis.name: {"slots": len(axis.exact_edges) - 1,
                                   "bounds": [float(axis.exact_edges[i]) for i in (0, -1)]}
                       for axis in grids[0]._axes}
    centers, seed_sets, deposited_sets = [], {}, {}
    for metal in metals:
        metal_key = atom_key(metal)
        neighbors, donors = [], []
        candidate_keys, deposited_keys = set(), set()
        for atom in atoms:
            if atom is metal or _scope(atom) != _scope(metal):
                continue
            key = atom_key(atom)
            distance = _distance(metal, atom)
            annotations = annotated.get(frozenset((metal_key, key)), [])
            cutoff = criteria.pair_cutoffs.get((_element(metal), _element(atom)))
            shell = None
            if cutoff is not None:
                if 0 < distance <= cutoff:
                    shell = "first"
                elif cutoff < distance <= cutoff + criteria.secondary_margin:
                    shell = "secondary"
            if distance > criteria.neighbor_search_radius and shell is None and not annotations:
                continue
            evidence = []
            if annotations:
                evidence.append("deposited_connectivity")
                deposited_keys.add(key)
            if shell is not None:
                evidence.append("geometric_candidate")
                candidate_keys.add(key)
            if not evidence:
                evidence.append("proximity_only")
            if shell == "first":
                donors.append(atom)
            neighbors.append({
                "cell": owners[key] if owners is not None else None,
                "atom": identity_record(atom), "distance": distance, "evidence": evidence,
                "shell": shell, "first_shell_cutoff": cutoff, "deposited_records": annotations,
                "annotation_outside_first_shell": bool(annotations and cutoff is not None and shell != "first"),
                "coincident_coordinates": distance == 0,
            })
        neighbors.sort(key=lambda row: row["distance"])
        fragment_atoms = _fragment(metal, [table[key] for key in candidate_keys | deposited_keys], atoms, neighbor_radius)
        geometry = _coordination_geometry(metal, donors, criteria.geometry_rms_limit)
        first_distances = [_distance(metal, atom) for atom in donors]
        center = {
            "metal": identity_record(metal), "neighbors": neighbors,
            "coordination_number": len(donors), "coordination_number_basis": "first_shell_geometric_candidates",
            "deposited_neighbor_count": len(deposited_keys),
            "distance_distribution": {"first_shell": first_distances,
                                      "minimum": min(first_distances, default=None),
                                      "maximum": max(first_distances, default=None),
                                      "mean": sum(first_distances) / len(first_distances) if first_distances else None},
            "geometry": geometry, "fragment": [identity_record(atom) for atom in fragment_atoms],
            "fragment_basis": "metal residue, deposited neighbors and first/secondary screened residues; optional neighborhood expansion",
        }
        if owners is not None:
            center["cells"] = {
                "metal": owners[metal_key],
                "coordinating_atoms": sorted({owners[key] for key in candidate_keys | deposited_keys}),
                "complete_residues": sorted({owners[atom_key(atom)] for atom in fragment_atoms}),
            }
        centers.append(center)
        seed_sets[metal_key] = candidate_keys
        deposited_sets[metal_key] = deposited_keys

    edges = []
    graph = defaultdict(set)
    for a, b in combinations(metals, 2):
        if _scope(a) != _scope(b):
            continue
        ka, kb = atom_key(a), atom_key(b)
        distance = _distance(a, b)
        shared_atoms = seed_sets[ka] & seed_sets[kb]
        shared_residues = {residue_key(table[k]) for k in seed_sets[ka]} & {
            residue_key(table[k]) for k in seed_sets[kb]}
        deposited_shared_atoms = deposited_sets[ka] & deposited_sets[kb]
        annotations = annotated.get(frozenset((ka, kb)), [])
        evidence = []
        if distance <= criteria.metal_proximity:
            evidence.append("geometric_metal_proximity")
        if shared_atoms:
            evidence.append("shared_geometric_donor_candidate")
        if shared_residues:
            evidence.append("shared_candidate_residue")
        if deposited_shared_atoms:
            evidence.append("shared_deposited_neighbor")
        if annotations:
            evidence.append("deposited_metal_connectivity")
        if not evidence:
            continue
        edge = {
            "metal_atoms": [identity_record(a), identity_record(b)], "distance": distance,
            "evidence": evidence, "shared_candidate_atoms": [identity_record(table[k]) for k in table if k in shared_atoms],
            "shared_candidate_residues": [key._asdict() for key in sorted(shared_residues, key=repr)],
            "shared_deposited_atoms": [identity_record(table[k]) for k in table if k in deposited_shared_atoms],
            "deposited_records": annotations,
        }
        edges.append((ka, kb, edge))
        graph[ka].add(kb)
        graph[kb].add(ka)
    clusters, visited = [], set()
    for key in (atom_key(metal) for metal in metals):
        if key in visited or not graph[key]:
            continue
        component, pending = set(), [key]
        while pending:
            node = pending.pop()
            if node in component:
                continue
            component.add(node)
            pending.extend(graph[node] - component)
        visited.update(component)
        cluster_edges = [edge for a, b, edge in edges if a in component and b in component]
        cluster_atoms = [table[key] for key in table if key in component]
        cluster = {
            "metal_atoms": [identity_record(atom) for atom in cluster_atoms],
            "edges": cluster_edges,
            "classification": ("proximity_only" if all(edge["evidence"] == ["geometric_metal_proximity"]
                                                        for edge in cluster_edges) else "candidate_multinuclear_cluster"),
            "contains_deposited_relationship": any(
                "deposited_metal_connectivity" in edge["evidence"] or "shared_deposited_neighbor" in edge["evidence"]
                for edge in cluster_edges),
        }
        if owners is not None:
            cluster["cells"] = sorted({owners[atom_key(atom)] for atom in cluster_atoms})
        clusters.append(cluster)

    sources = {}
    for atom in atoms:
        metadata = getattr(atom, "source_metadata", None)
        if metadata:
            sources[_scope(atom)[0]] = metadata
    return {
        "schema": "qcore.metal.v1", "grid": grid_record, "neighbor_radius": neighbor_radius, "criteria": criteria.as_record(), "selected_atom_count": len(atoms),
        "centers": centers, "clusters": clusters,
        "metal_pair_relationships": [edge for _, _, edge in edges],
        "connectivity": [record for record, _ in records],
        "sources": sources,
        "unclassified_elements": [identity_record(atom) for atom in atoms
                                  if _element(atom) not in METAL_ELEMENTS | KNOWN_NONMETAL_ELEMENTS],
        "limits": ["geometric candidates do not establish chemical coordination",
                   "source-specific component bond templates retained as source metadata",
                   "coordination number is first-shell candidate count",
                   "model and conformer exclusions remain in force",
                   "fragments are structural selections, not prepared quantum chemical models"],
    }


def write_analysis(path, analysis):
    """Write a deterministic JSON analysis without unrepresentable numbers."""
    destination = Path(path)
    destination.write_text(json.dumps(analysis, indent=2, ensure_ascii=False, allow_nan=False) + "\n",
                           encoding="utf-8")
    return destination
