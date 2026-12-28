"""Targeted deposited 6IQZ copper validation; no spatial grid benchmark."""
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import combinations
from math import dist
import json
from pathlib import Path
from statistics import mean

from Bio.PDB.MMCIF2Dict import MMCIF2Dict

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "benchmarks/structures/6IQZ"
RESULT = ROOT / "results/task_03_6iqz.json"
SHELLS = (2.4, 2.6, 2.8, 3.0, 3.5, 4.0)
DONORS = {"N", "O", "S", "SE"}


def pdb_site(line):
    return (line[21].strip(), int(line[22:26]), line[26].strip(),
            line[17:20].strip(), line[12:16].strip(), line[16].strip())


def pdb_reference(text):
    """Independent fixed-column selection and LINK/CONECT parsing for this one-model deposit."""
    rows = []
    for line in text.splitlines():
        if line.startswith(("ATOM  ", "HETATM")) and line[21] == "A":
            rows.append({"site": pdb_site(line), "serial": int(line[6:11]),
                         "element": line[76:78].strip().upper(),
                         "occupancy": float(line[54:60]),
                         "xyz": tuple(float(line[i:i+8]) for i in (30, 38, 46)),
                         "record": line[:6].strip()})
    grouped = defaultdict(list)
    for row in rows:
        grouped[row["record"], row["site"][:4]].append(row)
    atoms = []
    alternatives = []
    for (_, residue), members in grouped.items():
        scores = {label: mean(a["occupancy"] for a in members if a["site"][-1] == label)
                  for label in sorted({a["site"][-1] for a in members} - {""})}
        label = min(scores, key=lambda x: (-scores[x], x)) if scores else ""
        if scores:
            alternatives.append({"residue": residue, "selected": label, "mean_scores": scores})
        explicit_names = {a["site"][-2] for a in members if label and a["site"][-1] == label}
        atoms.extend(a for a in members if a["site"][-1] == label or
                     (a["site"][-1] == "" and a["site"][-2] not in explicit_names))
    by_site = {tuple(row["site"]): row for row in atoms}
    by_serial = {row["serial"]: row for row in atoms}
    assert len(by_site) == len(by_serial) == len(atoms)

    records = defaultdict(list)
    for line in text.splitlines():
        if line.startswith("LINK  "):
            a = pdb_site(line)
            b = (line[51].strip(), int(line[52:56]), line[56].strip(),
                 line[47:50].strip(), line[42:46].strip(), line[46].strip())
            if a not in by_site or b not in by_site:
                continue
            if "CU" not in {by_site[a]["element"], by_site[b]["element"]}:
                continue
            assert line[59:65].strip() == line[66:72].strip() == "1555"
            records[tuple(sorted((a,b)))].append({"type": "LINK",
                                                  "reported_distance_A": float(line[73:78]),
                                                  "raw": line.rstrip()})
        elif line.startswith("CONECT"):
            serials = [int(line[i:i+5]) for i in range(6, len(line), 5)
                       if line[i:i+5].strip()]
            if serials[0] not in by_serial:
                continue
            for serial in serials[1:]:
                if serial not in by_serial:
                    continue
                a, b = (by_serial[i] for i in (serials[0], serial))
                if "CU" in {a["element"], b["element"]}:
                    records[tuple(sorted((a["site"], b["site"])))].append(
                        {"type": "CONECT", "raw": line.rstrip()})
    return atoms, alternatives, records


def cif_reference(data):
    """Read struct_conn author/label fields independently of the production resolver."""
    rows = []
    for i, kind in enumerate(data["_struct_conn.conn_type_id"]):
        if kind != "metalc":
            continue
        cols = lambda name: data["_struct_conn." + name][i]
        keys = [(cols(f"ptnr{j}_auth_asym_id"), int(cols(f"ptnr{j}_auth_seq_id")),
                 "" if cols(f"pdbx_ptnr{j}_PDB_ins_code") in ("?", ".") else cols(f"pdbx_ptnr{j}_PDB_ins_code"),
                 cols(f"ptnr{j}_auth_comp_id"), cols(f"ptnr{j}_label_atom_id"),
                 "" if cols(f"pdbx_ptnr{j}_label_alt_id") in ("?", ".") else cols(f"pdbx_ptnr{j}_label_alt_id"))
                for j in (1,2)]
        rows.append({"pair": keys, "id": cols("id"), "type":kind,
                     "reported_distance_A": float(cols("pdbx_dist_value")),
                     "symmetry": [cols("ptnr1_symmetry"), cols("ptnr2_symmetry")]})
    return rows


def evaluate_reference():
    pdb = DATA / "6IQZ.pdb"
    cif = DATA / "6IQZ.cif"
    text = pdb.read_text()
    atoms, alternatives, records = pdb_reference(text)
    data = MMCIF2Dict(str(cif))
    connections = cif_reference(data)
    assert {tuple(sorted(record["pair"])) for record in connections} == set(records)
    cu = [a for a in atoms if a["element"] == "CU"]
    assert [a["site"][1] for a in cu] == [601, 602, 603, 604]
    centers = []
    for center in cu:
        contacts = []
        for donor in atoms:
            separation = dist(center["xyz"], donor["xyz"])
            if donor["element"] not in DONORS or separation > max(SHELLS):
                continue
            pair = tuple(sorted((center["site"], donor["site"])))
            sources = records.get(pair, [])
            annotations = [r for r in connections if tuple(sorted(r["pair"])) == pair]
            contacts.append({"atom": donor, "distance_A": separation,
                             "deposited_PDB_records": sources,
                             "deposited_mmcif_records": annotations,
                             "classification": "deposited" if sources else "geometric_only"})
        contacts.sort(key=lambda x:x["distance_A"])
        centers.append({"metal":center, "contacts": contacts,
                        "uniform_probe_counts": {str(d): sum(c["distance_A"] <= d for c in contacts) for d in SHELLS},
                        "deposited_count": sum(bool(c["deposited_PDB_records"]) for c in contacts)})
    observed = {tuple(c["atom"]["site"][1:5:2]) for c in centers[0]["contacts"] if c["deposited_PDB_records"]}
    assert observed == {(398,"HIS"), (457,"CYS"), (462,"HIS")}
    for center in centers:
        for c in center["contacts"]:
            for r in c["deposited_PDB_records"]:
                if "reported_distance_A" in r:
                    r["absolute_residual_A"] = abs(c["distance_A"] - r["reported_distance_A"])
                    # Two decimal places in LINK, three in struct_conn. Check both rounding intervals.
                    assert any(abs(x["reported_distance_A"] - r["reported_distance_A"]) <= .0055 for x in c["deposited_mmcif_records"])
            for r in c["deposited_mmcif_records"]:
                assert abs(c["distance_A"]-r["reported_distance_A"]) <= .0005
    revisions = data["_pdbx_audit_revision_history.ordinal"]
    return {
        "provenance": {"pdb_id":"6IQZ", "version": "2.2", "revision_date":data["_pdbx_audit_revision_history.revision_date"][-1],
                       "revision_count":len(revisions), "resolution_A":float(data["_reflns.d_resolution_high"][0]),
                       "title":data["_struct.title"][0], "primary_citation_DOI":data["_citation.pdbx_database_id_DOI"][0],
                       "files":[{"path":str(p.relative_to(ROOT)), "url":f"https://files.rcsb.org/download/{p.name}",
                                 "sha256":sha256(p.read_bytes()).hexdigest(), "byte_count":p.stat().st_size}
                                for p in (pdb,cif)]},
        "selection":{"model_index":0, "deposited_model":"1", "author_chain":"A",
                     "components":"all deposited components in selected chain",
                     "atom_count":len(atoms), "alternate_selection":alternatives,
                     "alternate_site_counts":dict(Counter(row["site"][-1] or "blank" for row in atoms))},
        "criteria":{"candidate_elements": sorted(DONORS), "distance_probes_A":SHELLS,
                    "uniform_probes_are_diagnostic_only":True},
        "centers":centers,
        "metal_pair_distances_A":[{"metals":[a["site"],b["site"]],"distance_A":dist(a["xyz"],b["xyz"])}
                                  for a,b in combinations(cu,2)],
        "unique_deposited_Cu_pairs":len(records),
        "independent_mmcif_metal_connections":connections,
    }


def render(result):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(2,2, figsize=(9,6.9),layout="constrained")
    fig.suptitle("6IQZ · deposited copper environments and geometric-only contact probes",
                 fontsize=14,fontweight="bold")
    palette = {"N":"#2368a0","O":"#b13c48","S":"#b58b16","SE":"#825798"}
    for ax, center in zip(axes.flat,result["centers"]):
        metal = center["metal"]
        ax.set_title(f"Cu{metal['site'][1]} · deposited occupancy {metal['occupancy']:.2f}",loc="left")
        for i, contact in enumerate(center["contacts"]):
            row = contact["atom"]; site = row["site"]; d = contact["distance_A"]
            col = palette[row["element"]]
            ax.hlines(i,0,d,color=col,alpha=.4,linestyle="-" if contact["deposited_PDB_records"] else ":")
            ax.scatter(d,i,c=col if contact["deposited_PDB_records"] else "white",
                       edgecolors=col, zorder=3)
        labels=[f"{c['atom']['site'][3]}{c['atom']['site'][1]} {c['atom']['site'][4]}" for c in center["contacts"]]
        ax.set(yticks=range(len(labels)),yticklabels=labels,xlim=(0,4.2),xlabel="Cu–donor distance (Å)")
        ax.invert_yaxis()
        ax.spines[["top","right"]].set_visible(False)
        ax.grid(axis="x",alpha=.2)
    fig.get_layout_engine().set(rect=(0,.04,1,.96))
    fig.text(.5, .005, "Filled = deposited LINK/CONECT; hollow = distance-only. N blue · O red · S ochre.",
             ha="center",fontsize=9)
    path = ROOT/"figures/task_03/6iqz_copper_contacts"
    path.parent.mkdir(parents=True,exist_ok=True)
    fig.savefig(path.with_suffix(".svg"),metadata={"Date":None})
    fig.savefig(path.with_suffix(".pdf"),metadata={"CreationDate":None})
    plt.close(fig)


def main():
    result=evaluate_reference()
    RESULT.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    render(result)


if __name__ == "__main__":
    main()
