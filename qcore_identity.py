"""Canonical selected molecular identity and lossless structural identifier ingestion."""
from collections import defaultdict
from collections.abc import Mapping
from dataclasses import dataclass
from hashlib import sha256
from io import StringIO
import math
from statistics import mean
from typing import NamedTuple

from Bio.PDB import parse_pdb_header
from Bio.PDB.MMCIF2Dict import MMCIF2Dict


class ResidueKey(NamedTuple):
    source: str
    model: int
    chain: str
    hetero: str
    sequence: int
    insertion: str
    component: str
    author_chain: str | None
    label_chain: str | None
    author_sequence: str | None
    label_sequence: str | None
    author_component: str | None
    label_component: str | None


class AtomKey(NamedTuple):
    residue: ResidueKey
    name: str
    altloc: str
    author_name: str | None
    label_name: str | None


WATER_COMPONENTS = {"HOH", "WAT", "H2O", "DOD"}
AMINO_ACIDS = set("ALA ARG ASN ASP CYS GLU GLN GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split())
MODIFIED_AMINO_ACIDS = {"MSE", "SEC", "PYL", "SEP", "TPO", "PTR"}
METALS = set("LI NA K RB CS MG CA SR BA AL MN FE CO NI CU ZN CD HG CR V MO W AG AU PT PD PB".split())
KNOWN_COFACTORS = {"HEM", "HEC", "FAD", "FMN", "NAD", "NAP", "NDP", "SAM", "SAH", "COA", "PLP", "TPP", "SF4", "FES"}


def residue_key(atom):
    """Identify a selected residue independently of presentation labels."""
    return ResidueKey(
        getattr(atom, "source_id", ""), getattr(atom, "modelo", 0), atom.cadeia,
        getattr(atom, "hetflag", "").strip(), atom.sequencia, atom.icode.strip(),
        atom.residuo, getattr(atom, "author_chain", None), getattr(atom, "label_chain", None),
        getattr(atom, "author_sequence", None), getattr(atom, "label_sequence", None),
        getattr(atom, "author_component", None), getattr(atom, "label_component", None),
    )


def atom_key(atom):
    """Identify an atom site and conformer without relying on deposited serials."""
    return AtomKey(residue_key(atom), atom.nome, getattr(atom, "altloc", "").strip(),
                   getattr(atom, "author_atom", None), getattr(atom, "label_atom", None))


def identity_record(atom):
    """Expose canonical identity and source coordinates in a JSON-ready record."""
    key = atom_key(atom)
    return {
        "residue_key": key.residue._asdict(),
        "atom_name": key.name,
        "altloc": key.altloc,
        "author_atom": key.author_name,
        "label_atom": key.label_name,
        "source_serial": getattr(atom, "source_serial", str(atom.id)),
        "source_row": getattr(atom, "source_row", None),
        "source_model": getattr(atom, "source_model", None),
        "occupancy": getattr(atom, "ocupacao", None),
        "element": getattr(atom, "tipo_atomo", None),
        "component_class": getattr(atom, "component_class", None),
        "polymer": getattr(atom, "polymer", None),
        "deposited_b_factor": getattr(atom, "deposited_b_factor", None),
        "coordinates": [atom.x, atom.y, atom.z],
        "conformer": getattr(atom, "conformer_provenance", None),
        "cif_identifiers": getattr(atom, "cif_identifiers", None),
    }


@dataclass(frozen=True)
class ParsedStructure:
    rows: tuple
    header: dict
    source: dict

    @property
    def models(self):
        return dict.fromkeys(row["modelo"] for row in self.rows)

    @property
    def model_labels(self):
        return {row["modelo"]: row["source_model"] for row in self.rows}


def _float(value):
    if value is None or value in ("", ".", "?"):
        return None
    number = float(value)
    if not math.isfinite(number):
        raise ValueError(f"Expected a finite structural number, received {value!r}")
    return number


def _text(value):
    return None if value is None or value in ("", ".", "?") else value


def _integer(value, default=0):
    try:
        return int(value)
    except (ValueError, TypeError):
        return default


def _classify(row, polymer, modified):
    component, element = row["residuo"].upper(), row["tipo_atomo"].upper()
    if component in WATER_COMPONENTS:
        return "water"
    if component in AMINO_ACIDS and polymer:
        return "standard_amino_acid"
    if modified or component in MODIFIED_AMINO_ACIDS:
        return "modified_amino_acid"
    if polymer:
        return "nonstandard_polymer"
    if element in METALS and component == element:
        return "metal_ion"
    if component in KNOWN_COFACTORS:
        return "cofactor"
    if component in {"GOL", "EDO", "PEG", "DMS", "MPD", "EOH", "IPA"}:
        return "solvent"
    return "other_hetero" if not component else "ligand"


def _row(source, row_id, model, source_model, record, xyz, display,
         namespaces, serial, altloc, occupancy, b_factor, element):
    chain, sequence, insertion, component, atom = display
    occupancy = _float(occupancy)
    if occupancy is not None and not 0 <= occupancy <= 1:
        raise ValueError(f"Occupancy outside [0, 1] on structural row {row_id}")
    values = tuple(map(_float, xyz))
    if None in values:
        raise ValueError(f"Missing coordinate on structural row {row_id}")
    display_id = _integer(serial, row_id)
    b_factor = _float(b_factor)
    return {
        "source_id": source["id"], "source_metadata": source,
        "source_row": row_id, "source_serial": serial, "source_model": source_model,
        "modelo": model, "id": display_id, "nome": atom, "residuo": component,
        "cadeia": chain, "sequencia": _integer(sequence), "icode": insertion,
        "hetflag": "" if record == "ATOM" else ("W" if component in WATER_COMPONENTS else f"H_{component}"),
        "altloc": altloc, "x": values[0], "y": values[1], "z": values[2],
        "ocupacao": occupancy, "b_factor": b_factor, "deposited_b_factor": b_factor,
        "tipo_atomo": element or "",
        **namespaces,
    }


def _pdb(text, source):
    rows = []
    model_index = -1
    source_model = "1"
    modified = set()
    source["connectivity"] = []
    source["modified_residue_records"] = []
    for number, line in enumerate(text.splitlines(), 1):
        record = line[:6].strip()
        if record == "MODRES":
            modified.add((line[16:17].strip(), line[18:22].strip(), line[22:23].strip(), line[12:15].strip()))
            source["modified_residue_records"].append(line)
        elif record in {"CONECT", "LINK", "SSBOND"}:
            source["connectivity"].append({"record": record, "raw": line})
        elif record == "MODEL":
            model_index += 1
            source_model = line[10:14].strip() or str(model_index + 1)
        elif record in {"ATOM", "HETATM"}:
            model_index = max(model_index, 0)
            sequence = line[22:26].strip()
            int(sequence)
            chain, insertion = line[21:22].strip(), line[26:27].strip()
            component, name = line[17:20].strip(), line[12:16].strip()
            display = (chain, sequence, insertion, component, name)
            namespaces = {"author_chain": chain, "author_sequence": sequence,
                          "author_component": component, "author_atom": name}
            rows.append(_row(source, number, model_index, source_model, record,
                             (line[30:38].strip(), line[38:46].strip(), line[46:54].strip()),
                             display, namespaces, line[6:11].strip(), line[16:17].strip(),
                             line[54:60].strip(), line[60:66].strip(), line[76:78].strip()))
    for row in rows:
        key = (row["cadeia"], row["author_sequence"], row["icode"], row["residuo"])
        is_modified = key in modified
        row["polymer"] = row["hetflag"] == "" or is_modified
        row["component_class"] = _classify(row, row["polymer"], is_modified)
    return rows, parse_pdb_header(StringIO(text))


def _cif(text, source):
    data = MMCIF2Dict(StringIO(text))
    groups = data.get("_atom_site.group_PDB", [])
    polymer_entities = set(data.get("_entity_poly.entity_id", []))
    source["connectivity"] = {column: values for column, values in data.items()
                              if column.startswith("_struct_conn.")}
    source["chemical_components"] = {column: values for column, values in data.items()
                                    if column.startswith(("_chem_comp.", "_chem_comp_atom.", "_chem_comp_bond."))}
    rows, model_indices = [], {}

    def raw_item(name, index):
        values = data.get(f"_atom_site.{name}")
        return values[index] if values is not None else None

    def item(name, index):
        return _text(raw_item(name, index))

    for index, record in enumerate(groups):
        if record not in {"ATOM", "HETATM"}:
            continue
        deposited_model = item("pdbx_PDB_model_num", index) or "1"
        model = model_indices.setdefault(deposited_model, len(model_indices))
        namespaces = {
            f"{prefix}_{role}": item(f"{'auth' if prefix == 'author' else 'label'}_{field}_id", index)
            for prefix in ("author", "label")
            for role, field in (("chain", "asym"), ("sequence", "seq"), ("component", "comp"), ("atom", "atom"))
        }
        author_or_label = [namespaces[f"author_{role}"] or namespaces[f"label_{role}"] or ""
                           for role in ("chain", "sequence", "component", "atom")]
        chain, sequence, component, name = author_or_label
        if not name or not component:
            raise ValueError(f"Missing atom or component identifier on atom-site row {index + 1}")
        row = _row(source, index + 1, model, deposited_model, record,
                   tuple(item(f"Cartn_{axis}", index) for axis in "xyz"),
                   (chain, sequence, item("pdbx_PDB_ins_code", index) or "", component, name),
                   namespaces, item("id", index), item("label_alt_id", index) or "",
                   item("occupancy", index), item("B_iso_or_equiv", index), item("type_symbol", index))
        entity = item("label_entity_id", index)
        row["cif_identifiers"] = {
            column: raw_item(column, index) for column in (
                "id", "auth_asym_id", "auth_seq_id", "auth_comp_id", "auth_atom_id",
                "label_asym_id", "label_seq_id", "label_comp_id", "label_atom_id", "label_entity_id",
                "label_alt_id", "pdbx_PDB_ins_code", "pdbx_PDB_model_num", "group_PDB", "occupancy",
            )
        }
        row["sequencia"] = _integer(sequence, _integer(namespaces["label_sequence"]))
        row["polymer"] = record == "ATOM" or entity in polymer_entities
        row["component_class"] = _classify(row, row["polymer"], False)
        rows.append(row)

    header = {"idcode": data.get("_entry.id", [""])[0],
              "title": data.get("_struct.title", [""])[0],
              "resolution": data.get("_refine.ls_d_res_high", [None])[0]}
    return rows, header


def read_structure(text, format_name, name, origin=None):
    """Preserve row-level deposited IDs and connectivity before conformer selection."""
    format_name = format_name.lower()
    if format_name == "mmcif":
        format_name = "cif"
    digest = sha256(text.encode("utf-8")).hexdigest()
    source = {"id": f"{format_name}:{name}:{digest}", "name": name,
              "format": format_name, "sha256_text": digest, "origin": origin}
    readers = {"pdb": _pdb, "cif": _cif}
    if format_name not in readers:
        raise ValueError(f"Unsupported format {format_name!r}")
    rows, header = readers[format_name](text, source)
    # Deposited serials are labels; duplicate canonical records are ambiguous.
    aliases = ("modelo", "cadeia", "hetflag", "sequencia", "icode", "residuo",
               "nome", "altloc", "author_chain", "label_chain", "author_sequence",
               "label_sequence", "author_component", "label_component",
               "author_atom", "label_atom")
    seen = set()
    for row in rows:
        identity = tuple(row.get(field) for field in aliases)
        if identity in seen:
            raise ValueError(f"Ambiguous repeated canonical atom record on structural row {row['source_row']}")
        seen.add(identity)
    return ParsedStructure(tuple(rows), header, source)


def selected_rows(structure, model_id=None, altloc=None):
    """Select one model and one coherent component/alternate per residue site.

    A mapping from deposited source row to alternate label can resolve specific
    residue sites without imposing that label on unrelated sites.
    """
    if not structure.rows:
        return []
    models = structure.models
    if model_id is None:
        model_id = next(iter(models))
    if model_id not in models:
        raise ValueError(f"Unknown model index {model_id}; available indices: {list(models)}")
    excluded_models = [model for model in models if model != model_id]

    sites = defaultdict(list)
    for row in structure.rows:
        if row["modelo"] != model_id:
            continue
        site = (row["cadeia"], row.get("author_chain"), row.get("label_chain"),
                row["sequencia"], row.get("author_sequence"), row.get("label_sequence"),
                row["icode"], "polymer" if row["polymer"] else row["hetflag"],
                None if row["polymer"] else row.get("label_component"))
        sites[site].append(row)

    overrides = dict(altloc) if isinstance(altloc, Mapping) else {}
    global_alternate = altloc if isinstance(altloc, str) else None
    selected = []
    for rows in sites.values():
        components = defaultdict(list)
        for row in rows:
            component = (row["residuo"], row.get("author_component"), row.get("label_component"))
            components[component].append(row)
        candidates = []
        for component_rows in components.values():
            alternates = sorted({row["altloc"] for row in component_rows if row["altloc"]}) or [""]
            for alternate in alternates:
                specific = [row for row in component_rows if row["altloc"] == alternate]
                names = {(row["nome"], row.get("label_atom")) for row in specific}
                shared = [row for row in component_rows if not row["altloc"]
                          and (row["nome"], row.get("label_atom")) not in names]
                occupancies = [row["ocupacao"] for row in specific if row["ocupacao"] is not None]
                score = mean(occupancies) if occupancies else -1.0
                candidates.append((score, alternate, specific + shared))

        site_overrides = {overrides.pop(row["source_row"]) for row in rows if row["source_row"] in overrides}
        if len(site_overrides) > 1:
            raise ValueError("Conflicting alternate selections for the same residue site.")
        requested_label = next(iter(site_overrides), global_alternate)
        explicit = bool(site_overrides) or (requested_label is not None and len(candidates) > 1)
        if explicit:
            requested = [option for option in candidates if option[1] == requested_label]
            if not requested:
                raise ValueError(f"Alternate {requested_label!r} unavailable at {rows[0]['cadeia']}:"
                                 f"{rows[0]['sequencia']}{rows[0]['icode']}")
        else:
            requested = candidates
        score, alternate, members = min(
            requested, key=lambda option: (-option[0], -len(option[2]), option[1],
                                           option[2][0]["residuo"], option[2][0]["source_row"]))
        member_rows = {row["source_row"] for row in members}
        alternatives = [{row["nome"] for row in candidate_members}
                        for _, _, candidate_members in candidates]
        provenance = {
            "choice": alternate, "mode": "explicit" if explicit else "automatic",
            "component": members[0]["residuo"], "mean_alternate_occupancy": score if score >= 0 else None,
            "excluded_model_indices": excluded_models,
            "alternate_atom_coverage_differs": any(group != alternatives[0] for group in alternatives),
            "alternate_occupancy_unknown": len(candidates) > 1 and any(option[0] < 0 for option in candidates),
            "excluded_sites": [{"source_row": row["source_row"], "name": row["nome"],
                                "component": row["residuo"], "altloc": row["altloc"],
                                "occupancy": row["ocupacao"]} for row in rows
                               if row["source_row"] not in member_rows],
        }
        selected.extend({**row, "conformer_provenance": provenance} for row in members)
    if overrides:
        raise ValueError(f"Alternate overrides refer to rows outside the selected model: {sorted(overrides)}")
    return sorted(selected, key=lambda row: row["source_row"])
