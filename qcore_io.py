"""Loss-aware coordinate exports and a selected-universe viewer bridge."""
from collections import defaultdict
import json
from statistics import mean, pstdev
from pathlib import Path

from Bio.PDB.mmcifio import MMCIFIO
from qcore_identity import atom_key, identity_record, residue_key

VIEWER_OBJECT = "qcore_selected_structure"


def b_statistics(atoms):
    """Population moments over reported B factors only, with coverage."""
    values = [a.b_factor for a in atoms if a.b_factor is not None]
    return (mean(values), pstdev(values), len(values)) if values else (None, None, 0)


def identity_json(atom):
    return json.dumps(identity_record(atom), ensure_ascii=False, allow_nan=False)


def _coordinate_rows(atoms):
    """Retain input positions even for externally edited or transformed copies."""
    rows = []
    derived = False
    for i, atom in enumerate(atoms, 1):
        row = {"row": i, **identity_record(atom)}
        initial = getattr(atom, "input_xyz", None)
        history = getattr(atom, "pose_history", ())
        if history or (initial is not None and initial != tuple(row["coordinates"])):
            derived = True
            row["input_xyz"] = initial
            row["pose_history"] = [json.loads(item) for item in history]
        rows.append(row)
    return rows, "derived" if derived else "original"


def write_identity_sidecar(path, atoms, coordinates=None):
    """Map 1-based exported atom rows to original identities and coordinates."""
    atoms = list(atoms)
    rows, frame = _coordinate_rows(atoms)
    if coordinates is not None:
        for row, point in zip(rows, coordinates, strict=True):
            row["exported_xyz"] = list(point)
    destination = Path(f"{path}.identity.json")
    destination.write_text(json.dumps({
        "coordinate_frame": frame if coordinates is None else "recentered_stack",
        "atoms": rows,
        "sources": source_records(atoms),
    }, ensure_ascii=False, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    return destination


def source_records(atoms):
    sources = {}
    for atom in atoms:
        metadata = getattr(atom, "source_metadata", None)
        if metadata:
            sources.setdefault(residue_key(atom).source, metadata)
    return sources


def export_grid_memberships(path, atoms, geometric, expanded):
    """Reference selected input rows without duplicating atom metadata per cell."""
    atoms = list(atoms)
    rows, frame = _coordinate_rows(atoms)
    atom_rows = {id(atom): i for i, atom in enumerate(atoms, 1)}
    selection = Path(f"{path}.membership.json")
    selection.write_text(json.dumps({
        "coordinate_frame": frame,
        "atoms": rows,
        "sources": source_records(atoms),
        "cells": [{"index": index,
                   "geometric_rows": [atom_rows[id(atom)] for atom in members],
                   "expanded_rows": [atom_rows[id(atom)] for atom in expanded[index]]}
                  for index, members in geometric.items()],
    }, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")


def export_pdb(atoms, filename, element_of, pdb_name):
    """Export the fixed-column subset with a separate complete identity map."""
    atoms = list(atoms)
    groups = defaultdict(list)
    for atom in atoms:
        key = residue_key(atom)
        groups[(key.source, atom.modelo)].append(atom)
    records = []
    numbered = []
    if len({source for source, _ in groups}) > 1:
        raise ValueError("Export each structural source separately.")
    labels = [getattr(group[0], "source_model", None) for group in groups.values()]
    preserve_labels = (all(label and str(label).isdigit() and 0 < int(label) <= 9999 for label in labels)
                       and len(set(labels)) == len(labels))
    for model_no, group in enumerate(groups.values(), 1):
        label = int(labels[model_no - 1]) if preserve_labels else model_no
        use_model = len(groups) > 1 or label != 1
        if use_model:
            records.append(f"MODEL     {label:4d}")
        emitted_keys = set()
        for atom in group:
            chain, insertion, alt = atom.cadeia.strip(), atom.icode.strip(), atom.altloc.strip()
            fields = (chain, insertion, alt)
            if any(len(value) > 1 or (value and not value.isascii()) for value in fields):
                raise ValueError("PDB cannot represent these identifiers. Export as mmCIF.")
            if not (-999 <= atom.sequencia <= 9999 and len(atom.residuo) <= 3 and len(atom.nome) <= 4):
                raise ValueError("PDB identifier field overflow. Export as mmCIF.")
            element = element_of(atom)
            coordinates = "".join(f"{value:8.3f}" for value in (atom.x, atom.y, atom.z))
            occupancy = f"{atom.ocupacao:6.2f}" if atom.ocupacao is not None else "      "
            bfactor = f"{atom.b_factor:6.2f}" if atom.b_factor is not None else "      "
            serial = len(numbered) + 1
            if len(coordinates) != 24 or len(occupancy) != 6 or len(bfactor) != 6 or serial > 99999:
                raise ValueError("PDB numeric field overflow. Export as mmCIF.")
            kind = "HETATM" if atom.hetflag.strip() else "ATOM  "
            emitted_key = (kind, chain, atom.sequencia, insertion, atom.residuo, atom.nome, alt)
            if emitted_key in emitted_keys:
                raise ValueError("PDB would collapse distinct atom identities. Export as mmCIF.")
            emitted_keys.add(emitted_key)
            records.append(
                f"{kind}{serial:5d} {pdb_name(atom.nome, element)}{alt or ' '}"
                f"{atom.residuo:>3s} {chain or ' '}{atom.sequencia:4d}{insertion or ' '}"
                f"   {coordinates}{occupancy}{bfactor}          {element:>2s}"
            )
            numbered.append(atom)
        if use_model:
            records.append("ENDMDL")
    records.append("END")
    Path(filename).write_text("\n".join(records) + "\n", encoding="ascii")
    write_identity_sidecar(filename, numbered)


def export_cif(atoms, filename, element_of):
    """Export named atom-site fields and both identifier namespaces if present."""
    atoms = list(atoms)
    if len({residue_key(atom).source for atom in atoms}) > 1:
        raise ValueError("Export each structural source separately.")
    columns = defaultdict(list)
    for i, atom in enumerate(atoms, 1):
        raw = getattr(atom, "cif_identifiers", {}) or {}
        def field(name, default):
            return raw.get(name, default) or default

        row = {
            "group_PDB": "HETATM" if atom.hetflag.strip() else "ATOM",
            "id": i, "type_symbol": element_of(atom) or "?",
            "label_atom_id": field("label_atom_id", atom.nome),
            "label_comp_id": field("label_comp_id", atom.residuo),
            "label_asym_id": field("label_asym_id", atom.cadeia or "."),
            "label_entity_id": field("label_entity_id", "?"),
            "label_seq_id": field("label_seq_id", "." if atom.hetflag.strip() else atom.sequencia),
            "label_alt_id": atom.altloc.strip() or ".",
            "pdbx_PDB_ins_code": atom.icode.strip() or "?",
            "Cartn_x": atom.x, "Cartn_y": atom.y, "Cartn_z": atom.z,
            "occupancy": atom.ocupacao if atom.ocupacao is not None else "?",
            "B_iso_or_equiv": atom.b_factor if atom.b_factor is not None else "?",
            "auth_atom_id": field("auth_atom_id", atom.nome),
            "auth_comp_id": field("auth_comp_id", atom.residuo),
            "auth_asym_id": field("auth_asym_id", atom.cadeia or "."),
            "auth_seq_id": field("auth_seq_id", atom.sequencia),
            "pdbx_PDB_model_num": field("pdbx_PDB_model_num", getattr(atom, "source_model", None) or atom.modelo + 1),
        }
        for name, value in row.items():
            columns[f"_atom_site.{name}"].append(str(value))

    writer = MMCIFIO()
    writer.set_dict({"data_": "qcore_selected", **columns})
    writer.save(str(filename))
    write_identity_sidecar(filename, atoms)


def load_pymol_model(cmd, atoms, element_of):
    """Load the selected coordinates and return canonical-key to viewer-ID map."""
    from chempy import Atom as ViewerAtom
    from chempy.models import Indexed

    atoms = list(atoms)
    mapping = {atom_key(atom): i for i, atom in enumerate(atoms, 1)}
    if len(mapping) != len(atoms):
        raise ValueError("The selected dataset has duplicate canonical atom identities.")
    model = Indexed()
    for original in atoms:
        atom = ViewerAtom()
        atom.id = mapping[atom_key(original)]
        atom.name, atom.resn = original.nome, original.residuo
        atom.chain, atom.resi = original.cadeia, f"{original.sequencia}{original.icode.strip()}"
        atom.alt, atom.symbol = original.altloc.strip(), element_of(original)
        atom.coord = [original.x, original.y, original.z]
        atom.b, atom.q = original.b_factor if original.b_factor is not None else 0.0, original.ocupacao if original.ocupacao is not None else 0.0
        atom.hetatm = bool(original.hetflag.strip())
        model.atom.append(atom)
    if not atoms:
        raise ValueError("No selected atoms are available for visualization.")
    cmd.delete(VIEWER_OBJECT)
    cmd.load_model(model, VIEWER_OBJECT)
    loaded = {atom.id: atom for atom in cmd.get_model(VIEWER_OBJECT).atom}
    if loaded.keys() != set(mapping.values()) or cmd.count_atoms(VIEWER_OBJECT) != len(atoms):
        cmd.delete(VIEWER_OBJECT)
        raise RuntimeError("PyMOL did not preserve the selected atom mapping.")
    return mapping


def viewer_selection(atoms, mapping):
    ids = [str(mapping[atom_key(atom)]) for atom in atoms]
    return f"({VIEWER_OBJECT} and id {'+'.join(ids)})" if ids else "none"
