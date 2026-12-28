"""Create hand-specified synthetic metal environments with exact coordinates."""
from pathlib import Path
import json

ROOT = Path(__file__).parent

# Serial, atom, residue, chain, sequence, element, xyz, structural record, alt, occupancy.
ROWS = [
    (1, "CU", "CU", "A", 101, "CU", (0, 0, 0), "HETATM", "", 1),
    (2, "CU", "CU", "A", 102, "CU", (4, 0, 0), "HETATM", "", 1),
    (3, "SG", "CYS", "A", 1, "S", (2, 0, 0), "ATOM", "", 1),
    (4, "CB", "CYS", "A", 1, "C", (3.5, 1.5, 0), "ATOM", "", 1),
    (5, "ND1", "HIS", "A", 2, "N", (-2, 0, 0), "ATOM", "", 1),
    (6, "CA", "HIS", "A", 2, "C", (-3.5, 1, 0), "ATOM", "", 1),
    (7, "NE2", "HIS", "A", 3, "N", (0, 2, 0), "ATOM", "A", .75),
    (8, "NE2", "HIS", "A", 3, "N", (0, 9, 0), "ATOM", "B", .25),
    (9, "O", "HOH", "A", 201, "O", (0, 0, 2.9), "HETATM", "", 1),
    (10, "O", "HOH", "A", 202, "O", (-7, 0, 0), "HETATM", "", 1),
    (11, "CA", "GLY", "A", 4, "C", (0, -1.7, 0), "ATOM", "", 1),
    (12, "ZN", "UNK", "A", 203, "", (0, 0, -1.6), "HETATM", "", 1),
    (13, "ZN", "ZN", "B", 103, "ZN", (20, 0, 0), "HETATM", "", 1),
    (14, "N1", "LIG", "B", 204, "N", (21.2, 1.2, 1.2), "HETATM", "", 1),
    (15, "N2", "LIG", "B", 204, "N", (21.2, -1.2, -1.2), "HETATM", "", 1),
    (16, "N3", "LIG", "B", 204, "N", (18.8, 1.2, -1.2), "HETATM", "", 1),
    (17, "N4", "LIG", "B", 204, "N", (18.8, -1.2, 1.2), "HETATM", "", 1),
    (18, "FE", "HEM", "C", 104, "FE", (40, 0, 0), "HETATM", "", 1),
    (19, "N1", "HEM", "C", 104, "N", (42, 0, 0), "HETATM", "", 1),
    (20, "N2", "HEM", "C", 104, "N", (38, 0, 0), "HETATM", "", 1),
    (21, "N3", "HEM", "C", 104, "N", (40, 2, 0), "HETATM", "", 1),
    (22, "N4", "HEM", "C", 104, "N", (40, -2, 0), "HETATM", "", 1),
    (23, "CA", "CA", "D", 105, "CA", (60, 0, 0), "HETATM", "", 1),
    (24, "O", "HOH", "D", 205, "O", (60, 2.4, 0), "HETATM", "", 1),
    (25, "MG", "MG", "D", 106, "MG", (63.5, 0, 0), "HETATM", "", 1),
]
SECOND = [
    (1, "CU", "CU", "A", 101, "CU", (100, 0, 0), "HETATM", "", 1),
    (3, "SG", "CYS", "A", 1, "S", (102, 0, 0), "ATOM", "", 1),
]

def atom_line(row):
    serial,name,res,chain,seq,element,xyz,record,alt,occ = row
    return (f"{record:<6s}{serial:5d} {name:^4s}{alt:1s}{res:>3s} {chain:1s}{seq:4d}    "
            f"{xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}{occ:6.2f}{20:6.2f}          {element:>2s}")

def link_line(a, b, dist):
    line = [" "] * 80
    line[0:6] = "LINK  "
    for off,row in ((12,a),(42,b)):
        _,name,res,chain,seq,*_,alt,_=row
        line[off:off+4] = f"{name:^4s}"
        line[off+4] = alt or " "
        line[off+5:off+8] = f"{res:>3s}"
        line[off+9] = chain
        line[off+10:off+14] = f"{seq:4d}"
    line[59:65] = "  1555"
    line[66:72] = "  1555"
    line[73:78] = f"{dist:5.2f}"
    return "".join(line)

def label_chain(row):
    return row[3] if row[7] == "ATOM" else f"H{row[4]}"

def cif_atom(row, model):
    serial,name,res,chain,seq,element,xyz,record,alt,occ=row
    label=label_chain(row)
    return (f"{record} {serial if model==1 else serial+500} {element or '?'} {name} {alt or '.'} "
            f"{res} {label} {'1' if record=='ATOM' else '2'} {seq if record=='ATOM' else '.'} ? "
            f"{xyz[0]} {xyz[1]} {xyz[2]} {occ} 20 {seq} {res} {chain} {name} {model}")

def cif_link(id_,a,b,dist):
    values=[id_,"metalc"]
    for row in (a,b):
        _,name,res,chain,seq,_,_,record,alt,_=row
        values.extend([label_chain(row),res,str(seq) if record=="ATOM" else ".",name,
                       alt or "?",chain,str(seq),res,name,"?","1_555"])
    return " ".join(values+[str(dist)])

def main():
    by_id = {r[0]:r for r in ROWS}
    links = [(1,3,2),(2,3,2),(1,5,2),(1,10,7)]
    pdb = [link_line(by_id[a],by_id[b],dist) for a,b,dist in links]
    for i, rows in ((1,ROWS),(2,SECOND)):
        pdb.extend([f"MODEL     {i:4d}",*(atom_line(row) for row in rows),"ENDMDL"])
    pdb.extend(["CONECT    1    7", "CONECT    2    3", "CONECT    1 9999","END"])
    (ROOT/"metal_environments.pdb").write_text("\n".join(pdb)+"\n")
    atom_fields="group_PDB id type_symbol label_atom_id label_alt_id label_comp_id label_asym_id label_entity_id label_seq_id pdbx_PDB_ins_code Cartn_x Cartn_y Cartn_z occupancy B_iso_or_equiv auth_seq_id auth_comp_id auth_asym_id auth_atom_id pdbx_PDB_model_num".split()
    cif = ["data_TASK03","loop_",*["_atom_site."+x for x in atom_fields]]
    # Tilt N4 by 45 degrees. Only one opposite angle changes from 180 to 135.
    tilted = [r if r[0] != 22 else (*r[:6], (40, -1.5, 1.5), *r[7:])
              for r in ROWS if 18 <= r[0] <= 22]
    (ROOT/"tilted.pdb").write_text("\n".join([*map(atom_line, tilted), "END", ""]))
    (ROOT/"tilted.cif").write_text("\n".join([*cif, *(cif_atom(r, 1) for r in tilted), "#", ""]))
    for model, rows in ((1,ROWS),(2,SECOND)):
        cif.extend(cif_atom(row, model) for row in rows)
    conn_fields=["id","conn_type_id"]
    for k in (1,2):
        conn_fields.extend([f"ptnr{k}_label_asym_id",f"ptnr{k}_label_comp_id",f"ptnr{k}_label_seq_id",f"ptnr{k}_label_atom_id",
                            f"pdbx_ptnr{k}_label_alt_id",f"ptnr{k}_auth_asym_id",f"ptnr{k}_auth_seq_id",f"ptnr{k}_auth_comp_id",
                            f"ptnr{k}_auth_atom_id",f"pdbx_ptnr{k}_PDB_ins_code",f"ptnr{k}_symmetry"])
    conn_fields.append("pdbx_dist_value")
    cif.extend(["#","loop_",*["_struct_conn."+x for x in conn_fields]])
    cif.extend(cif_link(f"link{i}",by_id[a],by_id[b],dist) for i,(a,b,dist) in enumerate(links,1))
    cif.append(cif_link("link5",by_id[1],by_id[7],2))
    cif.append("#")
    (ROOT/"metal_environments.cif").write_text("\n".join(cif)+"\n")
    expected={
        "selected_atoms_model_1":24,"selected_atoms_model_2":2,
        "metal_serials_model_1":[1,2,13,18,23,25],
        "unclassified_element_serial":12,"alpha_carbon_serial":11,
        "copper_101_distance_A":{"3":2.0,"5":2.0,"7":2.0,"9":2.9,"10":7.0},
        "copper_102_bridge_serial":3,"copper_bridge_atomic_distance_A":4.0,
        "tetrahedral_zinc_donor_serials":[14,15,16,17],
        "tetrahedral_zinc_donor_distance_A":(3*1.2**2)**.5,
        "tetrahedral_angle_degrees":109.47122063449069,
        "square_planar_fe_donor_serials":[19,20,21,22],"square_planar_angle_histogram":{"90":4,"180":2},
        "unrelated_nearby_metal_pair_serials":[23,25],"unrelated_nearby_metal_distance_A":3.5,
        "alternate_excluded_serial":8,
        "complete_coordination_residue_atoms_cu101":[3,4,5,6,7],
        "conflict_deposited_long_distance_serial":10
    }
    (ROOT/"expected.json").write_text(json.dumps(expected,indent=2)+"\n")

if __name__=="__main__":
    main()
